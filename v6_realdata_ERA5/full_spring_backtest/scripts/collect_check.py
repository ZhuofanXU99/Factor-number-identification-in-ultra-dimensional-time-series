"""Independent selector and forecast checks, transparent window summaries."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
import pandas as pd
from scipy.io import loadmat
from score_windows import ROOT,P,read_model
BASE=ROOT.parent/'backtest';CASES=P['cases'];PHASH=hashlib.sha256((ROOT/'protocol.json').read_bytes()).hexdigest()
metrics=[];loss=[];rep=[];ranks=[];params=[];checks=[];valgrid=[]
def branch(x,xi,cap):
    ratio=x[1:]/x[:-1]
    for k in range(cap+1):
        if np.all(ratio[k:k+3]>xi):return k
    raise AssertionError('no plateau')
for s in CASES:
    case=s['case_id'];folder=ROOT/'results'/case;meta=json.loads((ROOT/'cache'/case/'metadata.json').read_text())
    audit=json.loads((folder/'scoring_audit.json').read_text());assert audit['status']=='PASS' and audit['protocol_sha256']==PHASH
    for name,dest in [('forecast_metrics',metrics),('origin_losses',loss),('representation_metrics',rep),('validation_grid',valgrid)]:
        q=pd.read_csv(folder/(name+'.csv'));q['case_id']=case;q['season']=s['season'];q['window']=s['window'];q['final_days']=s['final_days'];dest.append(q)
    for phase in ['development','final']:
        z=loadmat(folder/phase/'selection.mat',simplify_cells=True);sp=z['sp'];xi=z['xi'];cap=int(z['cap']);T=int(sp['T'])
        calroot=BASE if s['window']=='full' and s['season']!='MAM' else ROOT
        eta=loadmat(calroot/'calibration'/f'T{T}'/'pool.mat',simplify_cells=True)['eta'];assert xi==np.sort(eta)[4999]
        rp=np.array([branch(x,xi,cap) for x in sp['upper']]);rm=np.array([branch(x,xi,cap) for x in sp['lower']]);path=pd.read_csv(folder/phase/'rank_path.csv');np.testing.assert_array_equal(rp,path.rPlus);np.testing.assert_array_equal(rm,path.rMinus)
        chi=np.array([np.max(np.abs(u[:a]-l[:a])) if a==b and a>0 else (0 if a==b else np.inf) for u,l,a,b in zip(sp['upper'],sp['lower'],rp,rm)])
        accepted=np.flatnonzero(chi<=.1);stop=int(accepted[0]) if len(accepted) else 23;rr=int(rp[stop]) if len(accepted) else int(max(rp[-1],rm[-1]));assert rr==z['rank']['rHat']
        ranks.append(dict(case_id=case,season=s['season'],window=s['window'],phase=phase,n=s['train_n'] if phase=='development' else s['final_n'],T=T,rank=rr,xi=xi,cap=cap))
        m=read_model(case,phase);raw=np.memmap(meta['binary_path'],dtype='<f4',mode='r',offset=meta['offset_hours']*meta['d']*4,shape=(s['total_n'],meta['d']))
        sample=np.array([0,45240,150000,meta['d']-1]);co=np.linalg.lstsq(m['design'],np.asarray(raw[:m['n'],sample],dtype=float),rcond=None)[0].T;err=float(np.max(np.abs(co-m['background'][sample])));assert err<1e-8
        assert len(m['time_unix'].ravel())==m['n'] and int(m['time_unix'].ravel()[-1])<int(pd.Timestamp(s['test_start'],tz='UTC').timestamp())
        checks.append(dict(case_id=case,phase=phase,rank_replay='PASS',background_error=err))
    chosen=json.loads((folder/'chosen_parameters.json').read_text());vg=pd.read_csv(folder/'validation_grid.csv');m=read_model(case,'final');arc=np.load(folder/'forecast_factors.npz');old=np.load(BASE/'results'/s['season']/'forecast_factors.npz');np.testing.assert_array_equal(arc['origin_unix'],old['origin_unix']);assert len(arc['origins'])==52
    maxbeta=0.;maxpred=0.
    for a in P['algorithms']:
        key=a+'__ER3';ch=chosen[key];best=vg[(vg.algorithm==a)&vg.stable].sort_values(['validation_MSE','ar_order','ridge'],ascending=[True,True,False]).iloc[0]
        assert ch['ar_order']==best.ar_order and ch['ridge']==best.ridge
        F=arc[key+'__scores'];mu=arc[key+'__mu'];sd=arc[key+'__scale'];beta=arc[key+'__beta'];p=int(arc[key+'__p']);lam=float(arc[key+'__ridge']);n=m['n'];z=(F[:n]-mu)/sd
        for j in range(F.shape[1]):
            D=np.column_stack([np.ones(n-p)]+[z[p-k:n-k,j] for k in range(1,p+1)])
            b=np.linalg.lstsq(np.vstack([D/np.sqrt(n-p),np.diag([0]+[np.sqrt(lam)]*p)]),np.r_[z[p:,j]/np.sqrt(n-p),np.zeros(p+1)],rcond=None)[0];maxbeta=max(maxbeta,float(abs(b-beta[j]).max()))
        for i in [0,25,51]:
            o=arc['origins'][i];hist=((F[o-p+1:o+1]-mu)/sd).tolist()
            for h in range(1,25):hist.append(beta[:,0]+np.sum(beta[:,1:]*np.array(hist[-p:][::-1]).T,axis=1))
            pred=np.array(hist[-1])*sd+mu;maxpred=max(maxpred,float(np.max(np.abs(pred-arc[key+'__pred'][i,1]))))
        params.append(dict(case_id=case,season=s['season'],window=s['window'],final_days=s['final_days'],algorithm=a,development_rank=ch['rank'],final_rank=m['rank_value'],ar_order=p,ridge=lam,validation_RMSE_24h=ch['RMSE_24h'],final_max_spectral_radius=float(arc[key+'__radius'].max(initial=0))))
    assert maxbeta<1e-7 and maxpred<1e-8
    fm=pd.read_csv(folder/'forecast_metrics.csv');ll=pd.read_csv(folder/'origin_losses.csv');om=pd.read_csv(BASE/'results'/s['season']/'forecast_metrics.csv')
    for a in ['persistence','seasonal24']:
        np.testing.assert_allclose(fm[(fm.algorithm==a)].weighted_MSE_K2,om[(om.algorithm==a)].weighted_MSE_K2,rtol=1e-12)
    for r in fm.itertuples():
        vals=ll[(ll.algorithm==r.algorithm)&(ll.horizon==r.horizon)].weighted_MSE_K2
        np.testing.assert_allclose(vals.mean(),r.weighted_RMSE_K**2,rtol=1e-12)
    checks.append(dict(case_id=case,phase='forecast',AR_beta_max_error=maxbeta,AR_recursive_error=maxpred,common_origins='PASS',baseline_unchanged='PASS',field_quadratic_error=audit['field_quadratic_max_error']))
metrics=pd.concat(metrics,ignore_index=True);loss=pd.concat(loss,ignore_index=True);rep=pd.concat(rep,ignore_index=True);params=pd.DataFrame(params);ranks=pd.DataFrame(ranks);valgrid=pd.concat(valgrid,ignore_index=True)
for name,df in [('all_forecast_metrics',metrics),('origin_losses',loss),('representation_metrics',rep),('parameters',params),('ranks',ranks),('validation_grid',valgrid)]:df.to_csv(ROOT/'tables'/f'{name}.csv',index=False)
main=metrics[(metrics.horizon==24)&(metrics.selector=='ER3')].merge(params,on=['case_id','season','window','final_days','algorithm'],suffixes=('','_parameter'))
rng=np.random.default_rng(20261103);boot={};ci=[];paired=[]
for season in ['MAM','JJA','SON','DJF']:
    starts=rng.integers(52,size=(2000,5));inds=((starts[:,:,None]+np.arange(12))%52).reshape(2000,-1)[:,:52];boot[season]=inds
for r in main.itertuples():
    q=loss[(loss.case_id==r.case_id)&(loss.horizon==24)];v=q[q.algorithm==r.algorithm].sort_values('origin_unix').weighted_MSE_K2.to_numpy();b=q[q.algorithm=='persistence'].sort_values('origin_unix').weighted_MSE_K2.to_numpy();inds=boot[r.season];skill=1-v[inds].mean(axis=1)/b[inds].mean(axis=1);lo,hi=np.quantile(skill,[.025,.975]);ci.append(dict(case_id=r.case_id,algorithm=r.algorithm,skill_lo=lo,skill_hi=hi))
    ov=loss[(loss.season==r.season)&(loss.window=='full')&(loss.algorithm==r.algorithm)&(loss.horizon==24)].sort_values('origin_unix').weighted_MSE_K2.to_numpy()
    delta=np.sqrt(v[inds].mean(axis=1))-np.sqrt(ov[inds].mean(axis=1));dl,dh=np.quantile(delta,[.025,.975]);paired.append(dict(case_id=r.case_id,season=r.season,algorithm=r.algorithm,window=r.window,delta_RMSE_vs_full=np.sqrt(v.mean())-np.sqrt(ov.mean()),delta_lo=dl,delta_hi=dh))
main=main.merge(pd.DataFrame(ci),on=['case_id','algorithm']);main.to_csv(ROOT/'tables/window_24h.csv',index=False)
pd.DataFrame(paired).to_csv(ROOT/'tables/paired_window_changes.csv',index=False)
selected=[];oracle=[]
for (season,a),q in main.groupby(['season','algorithm']):
    chosen=q.sort_values(['validation_RMSE_24h','final_days'],ascending=[True,False]).iloc[0].to_dict();chosen['selection_basis']='validation only';selected.append(chosen)
    best=q.sort_values('weighted_RMSE_K').iloc[0].to_dict();best['selection_basis']='test minimum; optimistic descriptive diagnostic';oracle.append(best)
pd.DataFrame(selected).to_csv(ROOT/'tables/validation_selected_windows.csv',index=False);pd.DataFrame(oracle).to_csv(ROOT/'tables/test_best_windows_diagnostic.csv',index=False)
counts=main.groupby(['algorithm','window']).skill_vs_persistence.agg(winning_seasons=lambda x:int((x>0).sum()),worst_season_skill='min',mean_skill='mean').reset_index();counts.to_csv(ROOT/'tables/four_season_counts.csv',index=False)
(ROOT/'validation/independent_checks.json').write_text(json.dumps(dict(status='PASS',cases=len(CASES),models=len(main),checks=checks,protocol_sha256=PHASH),indent=2)+'\n')
print(main[['season','algorithm','window','final_days','rank','validation_RMSE_24h','weighted_RMSE_K','skill_vs_persistence']].to_string(index=False))
print('VALIDATION_SELECTED');print(pd.DataFrame(selected)[['season','algorithm','window','skill_vs_persistence']].to_string(index=False));print('PASS')
