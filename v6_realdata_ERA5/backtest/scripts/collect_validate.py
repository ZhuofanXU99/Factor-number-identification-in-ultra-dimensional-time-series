"""Independent selector/AR/score checks and paired block uncertainty."""
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
from scipy.io import loadmat
from score_backtest import ROOT,P,read_model

SEASONS=[s['season'] for s in P['seasons']]
tables={}
for name in ['forecast_metrics','origin_losses','by_level','representation_metrics','validation_grid']:
    df=pd.concat([pd.read_csv(ROOT/'results'/s/(name+'.csv')) for s in SEASONS],ignore_index=True)
    df.to_csv(ROOT/'tables'/(name+'.csv'),index=False);tables[name]=df
metrics=tables['forecast_metrics'];loss=tables['origin_losses'];rep=tables['representation_metrics'];grid=tables['validation_grid']
assert len(metrics)==88 and len(rep)==32 and len(grid)==192
phash=hashlib.sha256((ROOT/'protocol.json').read_bytes()).hexdigest()
checks=[];ranks=[];selected=[]

def branch(x,xi,cap):
    ratio=x[1:]/x[:-1]
    for k in range(cap+1):
        if np.all(ratio[k:k+3]>xi):return k
    raise AssertionError('No plateau')

for s in P['seasons']:
    season=s['season'];meta=json.loads((ROOT/'cache'/season/'metadata.json').read_text())
    chosen=json.loads((ROOT/'results'/season/'chosen_parameters.json').read_text())
    for phase in ['development','final']:
        folder=ROOT/'results'/season/phase;audit=json.loads((folder/'complete.json').read_text());assert audit['protocol_sha256']==phash
        z=loadmat(folder/'selection.mat',simplify_cells=True);sp=z['sp'];xi=z['xi'];cap=int(z['cap']);cal=loadmat(ROOT/'calibration'/f"T{int(sp['T'])}"/'pool.mat',simplify_cells=True)
        eta=cal['eta'];order=int(np.ceil(len(eta)*.05));assert xi==np.sort(eta)[order-1]
        paths=pd.read_csv(folder/'rank_path.csv');rp=np.array([branch(x,xi,cap) for x in sp['upper']]);rm=np.array([branch(x,xi,cap) for x in sp['lower']]);np.testing.assert_array_equal(paths.rPlus,rp);np.testing.assert_array_equal(paths.rMinus,rm)
        chi=np.array([np.max(np.abs(up[:a]-dn[:a])) if a==b and a>0 else (0 if a==b else np.inf) for up,dn,a,b in zip(sp['upper'],sp['lower'],rp,rm)])
        accepted=np.flatnonzero(chi<=.1);stop=int(accepted[0]) if len(accepted) else 23;rank=int(rp[stop]) if len(accepted) else int(max(rp[-1],rm[-1]));assert rank==audit['ER3_rank']
        ranks.append(dict(season=season,phase=phase,n=audit['n'],T=audit['T'],rank=rank,xi=xi,search_cap=cap,stop_lag=stop+1,r_plus=int(rp[stop]),r_minus=int(rm[stop]),calibration_m=len(eta),seconds=audit['seconds']))
        # Independent regression for raw spatial rows, verifying training-only background.
        m=read_model(season,phase);n=m['n'];raw=np.memmap(ROOT/'cache'/season/'temperature.bin',dtype='<f4',mode='r',shape=(meta['n'],meta['d']))
        sample=np.array([0,45240,150000,300000,meta['d']-1]);truth=np.asarray(raw[:n,sample],dtype=float);coef=np.linalg.lstsq(m['design'],truth,rcond=None)[0].T
        bgerr=float(np.max(np.abs(coef-m['background'][sample])));assert bgerr<1e-8
        checks.append(dict(season=season,phase=phase,rank_replay='PASS',background_refit_max_error=bgerr))
    folder=ROOT/'results'/season;m=read_model(season,'final');arc=np.load(folder/'forecast_factors.npz');samples=np.load(folder/'sample_predictions.npz');maps=np.load(folder/'spatial_errors.npz');oo=arc['origins'];target=arc['targets']
    assert len(oo)==52 and oo.min()>=s['final_n'] and target.max()<s['total_n']
    assert np.all(target==oo[:,None]+np.array([6,24]))
    max_pred=0;max_beta=0;max_field=0
    for a in P['algorithms']:
        for sel in P['selectors']:
            key=a+'__'+sel;q=chosen[key];g=grid[(grid.season==season)&(grid.algorithm==a)&(grid.selector==sel)&grid.stable].sort_values(['validation_MSE','ar_order','ridge'],ascending=[True,True,False]).iloc[0]
            assert q['ar_order']==g.ar_order and q['ridge']==g.ridge
            r=m['rank_value'] if sel=='ER3' else int(sel[1:]);selected.append(dict(season=season,algorithm=a,selector=sel,development_rank=q['rank'],final_rank=r,ar_order=q['ar_order'],ridge=q['ridge'],validation_RMSE_6h=q['RMSE_6h'],validation_RMSE_24h=q['RMSE_24h'],final_max_spectral_radius=float(arc[key+'__radius'].max(initial=0))))
            F=arc[key+'__scores'];mu=arc[key+'__mu'];sd=arc[key+'__scale'];beta=arc[key+'__beta'];p=int(arc[key+'__p']);lam=float(arc[key+'__ridge']);n=s['final_n'];zz=(F[:n]-mu)/sd
            for j in range(r):
                X=np.column_stack([np.ones(n-p)]+[zz[p-k:n-k,j] for k in range(1,p+1)])
                independently=np.linalg.lstsq(np.vstack([X/np.sqrt(n-p),np.diag([0]+[np.sqrt(lam)]*p)]),np.r_[zz[p:,j]/np.sqrt(n-p),np.zeros(p+1)],rcond=None)[0]
                max_beta=max(max_beta,float(np.abs(independently-beta[j]).max()))
            for i in [0,17,51]:
                history=((F[:oo[i]+1]-mu)/sd).copy().tolist()
                for h in range(1,25):
                    lag=np.array(history[-p:][::-1]);f=beta[:,0]+np.sum(beta[:,1:]*lag.T,axis=1);history.append(f)
                    if h in [6,24]:
                        j=[6,24].index(h);out=f*sd+mu;max_pred=max(max_pred,float(np.abs(out-arc[key+'__pred'][i,j]).max()))
                        secs=meta['start_unix']+int(target[i,j])*3600;u=((secs-m['reference_origin'])/3600-m['reference_center'])/m['reference_scale'];hr=secs//3600%24;des=np.array([1,u,np.cos(2*np.pi*hr/24),np.sin(2*np.pi*hr/24),np.cos(4*np.pi*hr/24),np.sin(4*np.pi*hr/24)])
                        v=m['cp_basis'] if a=='cpca_ls' else m['eof_basis'];field=m['background'][samples['rows']]@des+v[samples['rows'],:r]@out
                        max_field=max(max_field,float(np.abs(field-samples[key][i,j]).max()))
    assert max_beta<1e-7 and max_pred<1e-8 and max_field<1e-8
    # Independently reconstruct all aggregate scores from per-origin, level and map data.
    plane_w=np.cos(np.deg2rad(maps['latitude']))[:,None]*np.ones((1,281));plane_w/=plane_w.sum()*12
    for row in metrics[metrics.season==season].itertuples():
        q=loss[(loss.season==season)&(loss.algorithm==row.algorithm)&(loss.selector==row.selector)&(loss.horizon==row.horizon)]
        np.testing.assert_allclose(q.weighted_MSE_K2.mean(),row.weighted_RMSE_K**2,rtol=1e-12)
        key=row.algorithm+'__'+row.selector if row.selector!='baseline' else row.algorithm
        np.testing.assert_allclose(np.sum(maps[key+f'__h{row.horizon}_sse']*plane_w)/52,row.weighted_RMSE_K**2,rtol=1e-12)
        lev=tables['by_level'];lev=lev[(lev.season==season)&(lev.algorithm==row.algorithm)&(lev.selector==row.selector)&(lev.horizon==row.horizon)]
        np.testing.assert_allclose(np.mean(lev.weighted_RMSE_K**2),row.weighted_RMSE_K**2,rtol=1e-12)
    for j,h in enumerate([6,24]):
        np.testing.assert_array_equal(samples['persistence'][:,j],np.asarray(raw[oo][:,samples['rows']]))
        np.testing.assert_array_equal(samples['seasonal24'][:,j],np.asarray(raw[oo+h-24][:,samples['rows']]))
    checks.append(dict(season=season,phase='forecast',AR_independent_beta_max_error=max_beta,AR_recursive_max_error=max_pred,field_sample_max_error=max_field,aggregate_checks='PASS',causal_cutoffs='PASS'))
pd.DataFrame(ranks).to_csv(ROOT/'tables/ranks.csv',index=False);pd.DataFrame(selected).to_csv(ROOT/'tables/selected_parameters.csv',index=False)

# Same bootstrap indices are used for every method in a season.
rng=np.random.default_rng(20261102);B=2000;block=12;paired=[];cis=[]
for season in SEASONS:
    no=52;starts=rng.integers(no,size=(B,int(np.ceil(no/block))));inds=((starts[:,:,None]+np.arange(block))%no).reshape(B,-1)[:,:no]
    for h in [6,24]:
        subset=loss[(loss.season==season)&(loss.horizon==h)]
        values={(a,s):q.sort_values('origin_unix').weighted_MSE_K2.to_numpy() for (a,s),q in subset.groupby(['algorithm','selector'])}
        baseline=values['persistence','baseline'];bsbase=baseline[inds].mean(axis=1)
        for (a,sel),v in values.items():
            vals=1-v[inds].mean(axis=1)/bsbase;lo,hi=np.quantile(vals,[.025,.975]);cis.append(dict(season=season,algorithm=a,selector=sel,horizon=h,skill_lo=lo,skill_hi=hi))
        for a in P['algorithms']:
            er=values[a,'ER3'];ber=er[inds].mean(axis=1)
            for sel in ['r8','r16','r24']:
                v=values[a,sel];bv=v[inds].mean(axis=1)
                delta=np.sqrt(ber)-np.sqrt(bv);gain=100*(1-np.sqrt(ber/bv));dl,dh=np.quantile(delta,[.025,.975]);gl,gh=np.quantile(gain,[.025,.975])
                paired.append(dict(season=season,algorithm=a,horizon=h,comparator=sel,ER3_RMSE_K=np.sqrt(er.mean()),fixed_RMSE_K=np.sqrt(v.mean()),delta_RMSE_K=np.sqrt(er.mean())-np.sqrt(v.mean()),delta_lo=dl,delta_hi=dh,RMSE_reduction_pct=100*(1-np.sqrt(er.mean()/v.mean())),reduction_lo=gl,reduction_hi=gh,bootstrap_B=B,block_origins=block))
pd.DataFrame(paired).to_csv(ROOT/'tables/paired_rank_comparison.csv',index=False)
metrics.merge(pd.DataFrame(cis),on=['season','algorithm','selector','horizon']).to_csv(ROOT/'tables/forecast_metrics.csv',index=False)
out=dict(status='PASS',checks=checks,counts=dict(seasons=4,model_fits=32,forecast_metric_rows=88,origin_loss_rows=len(loss),validation_candidates=192,rank_pair_comparisons=len(paired)),protocol_sha256=phash)
(ROOT/'validation/independent_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out['counts']));print('INDEPENDENT_VALIDATION_PASS')
