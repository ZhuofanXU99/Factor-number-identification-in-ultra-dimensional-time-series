"""Validate cached-spectrum alpha replay and describe early/tail ratio minima."""
from pathlib import Path
import hashlib,json,math
import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.stats import binom
from validate_results import replay

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'loger_ratio_alpha'
SEASONS=['DJF','MAM','JJA','SON'];ALPHAS=[.01,.05,.1,.2]

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def wilson(k,n):
    z=1.959963984540054;p=k/n;den=1+z*z/n
    mid=(p+z*z/(2*n))/den;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return max(0,mid-half),min(1,mid+half)

def run():
    tt=pd.read_csv(OUT/'tables/calibration_thresholds.csv');rr=pd.read_csv(OUT/'tables/rank_summary.csv');pp=pd.read_csv(OUT/'tables/all_lag_paths.csv')
    src=json.loads((OUT/'validation/sources.json').read_text())
    for row in src['data']:
        assert sha(row['calibration_source'])==row['calibration_sha256'];assert sha(row['spectra_source'])==row['spectra_sha256']
    for row in src['code']:assert sha(row['path'])==row['sha256']
    diagnostic=[];locals_=[];terminal=[];qs=[];uncertainty=[];checks=0;smallrows=[]
    for s in SEASONS:
        sp=loadmat(ROOT/f'loger_full_search/{s}/full_spectra.mat',simplify_cells=True)['sp'];T=int(sp['T'])
        pool=loadmat(OUT/f'calibration/{s}_pool.mat',simplify_cells=True);M=pool['calibration_M'];check=pool['check_M'];assert len(M)==499 and len(check)==199
        original=loadmat(next(x['calibration_source'] for x in src['data'] if x['season']==s),simplify_cells=True)['M'];assert np.array_equal(M,original[:499]) and np.array_equal(check,original[499:])
        ordered=np.sort(M);qarr={edge:[] for edge in ['upper','lowerMagnitude']};cs=[]
        for alpha in ALPHAS:
            ct=tt[(tt.season==s)&np.isclose(tt.alpha,alpha)].iloc[0];k=math.ceil(500*(1-alpha));floor=T**(-2/3)/2;c=max(ordered[k-1],floor)
            assert k==ct.order_index and abs(c-ct.cT)<1e-15;assert sum(check>c)==ct.check_gate_open
            r=rr[(rr.season==s)&np.isclose(rr.alpha,alpha)].iloc[0];out,path=replay(sp,'loger',T-1,np.nan,c)
            for key in ['rank','stop_lag','status','L_star','U_star']:assert out[key]==r[key]
            saved=pp[(pp.season==s)&np.isclose(pp.alpha,alpha)].sort_values('lag');assert len(saved)==24
            for q,(_,v) in zip(path,saved.iterrows()):
                for key in ['rPlus','rMinus','pairAccepted']:assert q[key]==v[key]
                assert np.isclose(q['chi'],v.chi);checks+=1
            # MC interval for the population (1-alpha) quantile; does not
            # estimate true rank uncertainty or selector false-positive rate.
            lo=int(binom.ppf(.025,499,1-alpha));hi=int(binom.ppf(.975,499,1-alpha))+1
            clo=max(floor,ordered[lo-1] if lo>=1 else 0.);chi=max(floor,ordered[hi-1] if hi<=499 else np.inf)
            wl,wh=wilson(int(ct.check_gate_open),199)
            qs.append(dict(**ct.to_dict(),c_MC95_low=clo,c_MC95_high=chi,MC_lower_order=lo,MC_upper_order=hi,gate_wilson95_low=wl,gate_wilson95_high=wh))
            for endpoint,cc in [('low',clo),('estimate',c),('high',chi)]:
                assert np.isfinite(cc)
                o,_=replay(sp,'loger',T-1,np.nan,cc);uncertainty.append(dict(season=s,alpha=alpha,endpoint=endpoint,cT=cc,**o))
            # Restricted-prefix counts are labelled diagnostics, not the
            # requested main full-spectrum estimator.
            for cap in [16,64,128,512]:
                o,_=replay(sp,'loger',cap,np.nan,c);smallrows.append(dict(season=s,alpha=alpha,prefix=cap,**o))
            cs.append(c)
            for edge in ['upper','lowerMagnitude']:
                x=sp[edge];L=np.log1p(np.maximum(x/2-1,0));Q=(L[:,1:]+c)/(L[:,:-1]+c);qarr[edge].append(Q)
                assert np.all(Q>0) and np.all(Q<=1+1e-14)
                for h,q in enumerate(Q,1):
                    win=int(np.argmin(q))+1;mins={cap:int(np.argmin(q[:cap]))+1 for cap in [16,64,128,512]};p16=mins[16]
                    informative=int(sum(x[h-1]>2));assert informative>=1
                    assert int(np.argmin(q[:informative]))+1==win
                    later=np.flatnonzero(q[16:]<q[p16-1]);replaced=int(later[0])+17 if len(later) else np.nan
                    # Interior local minima only; j=1 may be a boundary low.
                    loc=np.flatnonzero((q[1:63]<q[:62])&(q[1:63]<q[2:64]))+2
                    second=np.min(np.delete(q,win-1));record_indices=np.flatnonzero(np.r_[True,q[1:]<np.minimum.accumulate(q[:-1])])+1
                    diagnostic.append(dict(season=s,alpha=alpha,lag=h,edge=edge,cT=c,rank_global=win,q_global=q[win-1],rank_prefix16=p16,q_prefix16=q[p16-1],rank_prefix64=mins[64],rank_prefix128=mins[128],rank_prefix512=mins[512],first_interior_min64=int(loc[0]) if len(loc) else np.nan,n_interior_min64=len(loc),j1_boundary_low=q[0]<q[1],first_later_better_than_prefix16=replaced,ratio_gap_early_minus_global=q[p16-1]-q[win-1],record_lows=len(record_indices),global_margin=second-q[win-1],x_at_global=x[h-1,win-1],x_after_global=x[h-1,win],log_edge_crossing=int(sum(x[h-1]>2)),at_edge_crossing=win==sum(x[h-1]>2)))
                    for j in loc:locals_.append(dict(season=s,alpha=alpha,lag=h,edge=edge,j=j,ratio=q[j-1],drop_from_left=q[j-2]-q[j-1],rise_to_right=q[j]-q[j-1]))
                q=Q[23]
                terminal.append(pd.DataFrame(dict(season=s,alpha=alpha,edge=edge,j=np.arange(1,T),ratio=q,log_score_current=L[23,:-1],log_score_next=L[23,1:])))
        np.savez_compressed(OUT/f'results/{s}_ratios.npz',alpha=ALPHAS,cT=cs,ratio_plus=qarr['upper'],ratio_minus=qarr['lowerMagnitude'])
        # Restore exact historical alpha=.05 decisions in both main domains.
        old=pd.read_csv(ROOT/'loger_full_search/rank_summary.csv');old=old[(old.season==s)&(old.full_search==1)].iloc[0]
        now=rr[(rr.season==s)&np.isclose(rr.alpha,.05)].iloc[0]
        assert now['rank']==old['rank'] and now.r_plus_stop==old.r_plus_stop and now.r_minus_stop==old.r_minus_stop
    pd.DataFrame(qs).to_csv(OUT/'tables/calibration_summary.csv',index=False)
    pd.DataFrame(diagnostic).to_csv(OUT/'tables/ratio_diagnostics_all_lags.csv',index=False)
    pd.DataFrame(diagnostic).query('lag==24').to_csv(OUT/'tables/ratio_diagnostics_lag24.csv',index=False)
    pd.DataFrame(locals_).to_csv(OUT/'tables/local_minima_first64.csv',index=False)
    pd.DataFrame(smallrows).to_csv(OUT/'tables/prefix_diagnostics.csv',index=False)
    pd.DataFrame(uncertainty).to_csv(OUT/'tables/calibration_rank_MC_sensitivity.csv',index=False)
    pd.concat(terminal,ignore_index=True).to_csv(OUT/'tables/ratios_lag24.csv.gz',index=False,compression='gzip')
    changed=[]
    for s in SEASONS:
        baseline=pp[(pp.season==s)&np.isclose(pp.alpha,.05)].sort_values('lag')
        for alpha in ALPHAS:
            q=pp[(pp.season==s)&np.isclose(pp.alpha,alpha)].sort_values('lag');n=int(sum(q.rPlus.to_numpy()!=baseline.rPlus.to_numpy())+sum(q.rMinus.to_numpy()!=baseline.rMinus.to_numpy()))
            changed.append(dict(season=s,alpha=alpha,changed_branches_vs_alpha05=n,total_branches=48))
    pd.DataFrame(changed).to_csv(OUT/'tables/path_changes.csv',index=False)
    audit=dict(status='PASS',alpha_settings=16,lag_paths_checked=checks,branch_diagnostics=len(diagnostic),all_ratio_count=sum(np.load(OUT/f'results/{s}_ratios.npz')['ratio_plus'].size*2 for s in SEASONS),calibration_draws_per_season=499,independent_gate_draws_per_season=199,baseline_alpha05_reproduced=True,source_hashes_verified=True,full_domain_equals_informative_log_domain=True,new_calibration_draws=0,new_spectral_computations=0)
    (OUT/'validation/independent_validation.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))

if __name__=='__main__':run()
