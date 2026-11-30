"""Independent NumPy replay of the MATLAB selectors and numerical checks."""
from pathlib import Path
import json, math, sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.stats import binom
ROOT=Path(__file__).resolve().parents[1];V4=ROOT.parent/'v4_realdata_ERA5';V5=ROOT.parent/'v5_realdata_ERA5'
SEASONS=['DJF','MAM','JJA','SON']

def branch(x,method,cap,xi,c):
    if method=='loger':
        z=np.log1p(np.maximum(x[:cap+1]/2-1,0))
        if z[0]<=c:return 0,'gate_closed'
        return int(np.argmin((z[1:]+c)/(z[:-1]+c)))+1,'argmin'
    theta=x[1:cap+4]/x[:cap+3]
    hits=np.flatnonzero(np.convolve((theta>xi).astype(int),np.ones(3,dtype=int),'valid')==3)
    if len(hits):
        k=int(hits[0]);return k,('confirmed_at_cap' if k==cap else 'confirmed')
    return cap,'no_plateau_cap'

def replay(sp,method,cap,xi,c):
    path=[]
    for h,(u,l) in enumerate(zip(sp['upper'],sp['lowerMagnitude']),1):
        rp,ps=branch(u,method,cap,xi,c);rm,ms=branch(l,method,cap,xi,c)
        chi=np.inf if rp!=rm else (0. if rp==0 else float(np.max(np.abs(u[:rp]-l[:rp]))))
        path.append(dict(lag=h,rPlus=rp,rMinus=rm,chi=chi,pairAccepted=chi<=.1,branchStatusPlus=ps,branchStatusMinus=ms))
    accept=[x for x in path if x['pairAccepted']];s=accept[0] if accept else path[-1]
    lower=max(max(x['rPlus'],x['rMinus']) for x in path);us=[x['rPlus']+x['rMinus'] for x in path]
    return dict(rank=max(s['rPlus'],s['rMinus']),stop_lag=s['lag'],status='accepted' if accept else 'terminal',L_star=max(lower,max(us)-min(us)),U_star=max(us)),path

def run():
    ranks=pd.read_csv(ROOT/'tables/rank_sensitivity.csv');paths=pd.read_csv(ROOT/'tables/all_lag_paths.csv')
    spectra={s:loadmat(ROOT/f'results/{s}/spectra.mat',simplify_cells=True)['sp'] for s in SEASONS}
    checked=0
    for _,r in ranks.iterrows():
        out,path=replay(spectra[r.season],r.method,int(r.rbar),r.xi,r.log_c)
        for key in ['rank','stop_lag','status','L_star','U_star']:assert out[key]==r[key],(r.to_dict(),key,out)
        saved=paths[(paths.season==r.season)&(paths.method==r.method)&(paths.rbar==r.rbar)&(paths.m==r.m)&np.isclose(paths.alpha,r.alpha)].sort_values('lag')
        assert len(saved)==24
        for p,(_,q) in zip(path,saved.iterrows()):
            for key in ['rPlus','rMinus','pairAccepted','branchStatusPlus','branchStatusMinus']:assert p[key]==q[key],(r.to_dict(),p,key,q[key])
            assert np.isclose(p['chi'],q.chi,atol=1e-8,rtol=1e-11)
            assert bool(q.isStop)==(p['lag']==out['stop_lag'])
        checked+=24
    quantiles=[]
    for T in [2136,2160,2184]:
        eta=loadmat(ROOT/f'calibration/T{T}/pool.mat',simplify_cells=True)['eta'];assert len(eta)==99999
        tt=pd.read_csv(ROOT/f'calibration/T{T}/thresholds.csv')
        for _,q in tt.iterrows():
            n=int(q.m);a=q.alpha;x=np.sort(eta[:n]);k=math.ceil(n*a)
            assert int(q.order_index)==k and abs(q.xi-x[k-1])<1e-14
            # Distribution-free order-statistic coverage for the population quantile.
            # A lower index of 0 means an uninformative lower endpoint of 0.
            lo=int(binom.ppf(.025,n,a));hi=int(binom.ppf(.975,n,a))+1
            low=x[lo-1] if lo>=1 else 0.;high=x[hi-1] if hi<=n else 1.
            quantiles.append(dict(T=T,m=n,alpha=a,xi=q.xi,order_index=k,ci95_low=low,ci95_high=high,lower_order=lo,upper_order=hi))
    qc=pd.DataFrame(quantiles);qc.to_csv(ROOT/'tables/calibration_summary.csv',index=False)
    uncertainty=[]
    for s,sp in spectra.items():
        for cap in [16,128]:
            for _,q in qc[qc['T']==sp['T']].query('m==99999').iterrows():
                for label,xi in [('low',q.ci95_low),('estimate',q.xi),('high',q.ci95_high)]:
                    out,_=replay(sp,'er3',cap,xi,np.nan)
                    uncertainty.append(dict(season=s,rbar=cap,alpha=q.alpha,threshold_endpoint=label,xi=xi,**out))
    pd.DataFrame(uncertainty).to_csv(ROOT/'tables/calibration_rank_uncertainty.csv',index=False)
    main=ranks[(ranks.rbar==16)&((ranks.method=='loger')|((ranks.m==99999)&np.isclose(ranks.alpha,.05)))].copy()
    main.to_csv(ROOT/'tables/main_rank_comparison.csv',index=False)
    result=dict(status='PASS',selector_configurations=len(ranks),lag_paths_verified=checked,independent_replay='NumPy; no calls to MATLAB selector functions',quantile_rows_verified=len(qc))
    metrics_file=ROOT/'tables/reconstruction_metrics.csv'
    if metrics_file.exists():
        metrics=pd.read_csv(metrics_file);comparisons=[]
        for s in SEASONS:
            orig=pd.read_csv(V4/f'results/{s}/reconstruction_metrics.csv');upper=pd.read_csv(V5/f'results/{s}/upper_rank/reconstruction_metrics.csv')
            for source,old in [('Log-ER',orig[orig.rank_source=='Log-ER']),('v5 U*=17',upper)]:
                for _,q in old[old.algorithm.isin(['cpca_ls','eof'])].iterrows():
                    new=metrics[(metrics.season==s)&(metrics['rank']==q['rank'])&(metrics.algorithm==q.algorithm)].iloc[0]
                    error=max(abs(new.R2-q.R2),abs(new.weighted_R2-q.weighted_R2),abs(new.weighted_RMSE_K-q.weighted_RMSE_K))
                    assert error<1e-7,(s,source,q.algorithm,error)
                    comparisons.append(dict(season=s,source=source,algorithm=q.algorithm,rank=int(q['rank']),max_metric_abs_difference=error))
        pd.DataFrame(comparisons).to_csv(ROOT/'validation/baseline_reconstruction_replay.csv',index=False)
        result.update(reconstruction_baseline_rows_verified=len(comparisons),max_reconstruction_baseline_error=max(x['max_metric_abs_difference'] for x in comparisons))
    (ROOT/'validation/independent_validation.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))

if __name__=='__main__':run()
