"""Score the selected final windows and plot training/test fields without refitting.

Training 24h errors are fitted-sample diagnostics: parameters use the entire
training window. Test scores retain the original causal information set.
Snapshots are fixed by calendar position, never selected by performance.
"""
import json
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from score_updated import ROOT, P, read_model, make_design, predict
from make_assets import SEASONS, ALGS, AN, COL, LAT, LON, PRESS, DIMS, W, land, save

TAB = ROOT/'tables'
NXY = len(LAT)*len(LON)


def score(season):
    s = next(v for v in P['seasons'] if v['season'] == season)
    meta = json.loads((ROOT/f'cache/{season}/metadata.json').read_text())
    m = read_model(season, 'final')
    n, end, r, d = m['n'], s['total_n'], m['rank_value'], meta['d']
    assert n == s['final_n']
    raw = np.memmap(meta['binary_path'], dtype='<f4', mode='r',
                    offset=meta['offset_hours']*d*4, shape=(end,d))
    z = np.load(ROOT/f'results/{season}/forecast_factors.npz')
    oo = {'train': np.arange(24, n-24, 6), 'test': z['origins']}
    idx = {'train': np.arange(n), 'test': np.arange(n,end)}
    # Training snapshot: middle training day at 12 UTC.
    # Test snapshots: origin days 1, 7, 13 at 12 UTC; all predict exactly +24h.
    trtime = (n//48)*24 + 12
    snap_origins = n + np.array([0,6,12])*24 + 12
    snap_targets = snap_origins + 24
    snap_test_ids = np.array([int(np.flatnonzero(oo['test']==o)[0]) for o in snap_origins])
    assert np.all(snap_targets < end)
    design = make_design(np.arange(end),meta,m)
    fac = {a:z[a+'__ER3__scores'] for a in ALGS}
    bases = {a:m['cp_basis' if a=='cpca_ls' else 'eof_basis'][:,:r] for a in ALGS}
    pred = {}
    for a in ALGS:
        key = a+'__ER3__'
        ar = {k:z[key+k] for k in ['mu','scale','beta']}
        ar['p'] = int(z[key+'p'])
        pred[a,'train'] = predict(ar,fac[a],oo['train'])[:,1]
        pred[a,'test'] = z[key+'pred'][:,1]
        np.testing.assert_allclose(predict(ar,fac[a],oo['test'])[:,1],pred[a,'test'],rtol=1e-12,atol=1e-9)
    counts = {('representation',p):len(idx[p]) for p in idx}
    counts.update({('24h',p):len(oo[p]) for p in oo})
    keys = [(task,part,a) for task in ['representation','24h'] for part in ['train','test']
            for a in (ALGS if task=='representation' else ALGS+['persistence'])]
    # Accumulate SSE per grid/level; spatial aggregation is checked independently.
    sse = {k:np.zeros(d) for k in keys}
    origin_mse = {k:np.zeros(counts[k[:2]]) for k in keys}
    energy = {part:0. for part in idx}
    snap = {'train_index':trtime,'test_origins':snap_origins,'test_targets':snap_targets,
            'rank':r,'train_n':n,'start_unix':meta['start_unix']}
    for key in ['train_truth','train_cpca_ls','train_eof']:
        snap[key] = np.empty(d)
    for key in ['test_truth','test_cpca_ls','test_eof','test_persistence']:
        snap[key] = np.empty((3,d))
    for lo in range(0,d,8192):
        hi=min(d,lo+8192); sl=slice(lo,hi)
        truth=np.asarray(raw[:,sl],dtype=np.float64)
        bg=design@m['background'][sl].T
        y=truth-bg
        snap['train_truth'][sl]=truth[trtime]
        snap['test_truth'][:,sl]=truth[snap_targets]
        snap['test_persistence'][:,sl]=truth[snap_origins]
        for part,ii in idx.items(): energy[part]+=float(np.sum(y[ii]**2,axis=0)@W[sl])
        for a in ALGS:
            reconstruction=fac[a]@bases[a][sl].T+bg
            snap['train_'+a][sl]=reconstruction[trtime]
            for part,ii in idx.items():
                err=reconstruction[ii]-truth[ii]; se=err**2; key=('representation',part,a)
                sse[key][sl]=se.sum(axis=0); origin_mse[key]+=se@W[sl]
            for part,orig in oo.items():
                forecast=pred[a,part]@bases[a][sl].T+bg[orig+24]
                err=forecast-truth[orig+24];se=err**2;key=('24h',part,a)
                sse[key][sl]=se.sum(axis=0);origin_mse[key]+=se@W[sl]
                if part=='test':snap['test_'+a][:,sl]=forecast[snap_test_ids]
        for part,orig in oo.items():
            se=(truth[orig]-truth[orig+24])**2;key=('24h',part,'persistence')
            sse[key][sl]=se.sum(axis=0);origin_mse[key]+=se@W[sl]
        if lo//8192%16==0:print('FIELDS',season,hi,'/',d,flush=True)
    rows=[];maps={};max_error=0.
    for task,part,a in keys:
        key=(task,part,a);count=counts[task,part]
        mse=float(W@sse[key]/count)
        max_error=max(max_error,abs(mse-origin_mse[key].mean()))
        rows.append(dict(season=season,algorithm=a,rank=r if a!='persistence' else 0,
                         train_days=n//24,task=task,split=part,n_samples=count,
                         first_index=int(idx[part][0] if task=='representation' else oo[part][0]),
                         last_index=int(idx[part][-1] if task=='representation' else oo[part][-1]),
                         weighted_MSE_K2=mse,weighted_RMSE_K=np.sqrt(mse),
                         weighted_R2=(1-float(W@sse[key])/energy[part]) if task=='representation' else None,
                         role=('fitted-sample diagnostic' if part=='train' else
                               'target-observed representation' if task=='representation' else 'out-of-sample 24h forecast')))
        maps['__'.join(key)]=np.sqrt(sse[key].reshape(DIMS,order='F')/count)
    metrics=pd.DataFrame(rows)
    oldfore=pd.read_csv(TAB/'forecast_24h.csv');oldrep=pd.read_csv(TAB/'representation_metrics.csv')
    for a in ALGS+['persistence']:
        new=metrics[(metrics.task=='24h')&(metrics.split=='test')&(metrics.algorithm==a)].iloc[0]
        old=oldfore[(oldfore.season==season)&(oldfore.algorithm==a)&oldfore.selector.isin(['ER3','baseline'])].iloc[0]
        np.testing.assert_allclose(new.weighted_MSE_K2,old.weighted_MSE_K2,rtol=1e-10,atol=1e-8)
    for a in ALGS:
        new=metrics[(metrics.task=='representation')&(metrics.split=='test')&(metrics.algorithm==a)].iloc[0]
        old=oldrep[(oldrep.season==season)&(oldrep.algorithm==a)&(oldrep.selector=='ER3')].iloc[0]
        np.testing.assert_allclose([new.weighted_RMSE_K,new.weighted_R2],[old.weighted_RMSE_K,old.weighted_R2],rtol=1e-10,atol=1e-8)
    assert max_error<1e-8
    # Independently recover training CP coefficients on sampled hours from raw fields.
    samples=np.array([0,n//2,n-1]);Y=np.asarray(raw[samples],dtype=np.float64)-design[samples]@m['background'].T
    for a in ALGS:
        recovered=np.linalg.solve(bases[a].T@bases[a],(Y@bases[a]).T).T
        np.testing.assert_allclose(recovered,fac[a][samples],rtol=1e-7,atol=1e-6)
    out=ROOT/f'results/{season}'
    metrics.to_csv(out/'train_test_metrics.csv',index=False)
    np.savez_compressed(out/'train_test_maps.npz',**maps)
    np.savez_compressed(out/'train_test_snapshots.npz',**snap)
    (ROOT/f'check/train_test_{season}.json').write_text(json.dumps(dict(status='PASS',season=season,
        final_days=n//24,rank=r,train_24h_origins=len(oo['train']),test_24h_origins=len(oo['test']),
        independent_aggregation_max_error=max_error,tests=['Original test scores reproduced from temperature fields',
        'Original test representation reproduced','Saved AR predictions independently regenerated',
        'Training coefficients checked by sampled raw-field LS','Grid SSE and origin MSE aggregates agree'],
        snapshot_policy='Training middle day 12 UTC; test origin days 1/7/13 at 12 UTC; both 200/500 hPa'),indent=2)+'\n')
    print('SCORE_COMPLETE',season,flush=True)


def plot_snapshots(season):
    z=np.load(ROOT/f'results/{season}/train_test_snapshots.npz')
    r=int(z['rank']);n=int(z['train_n']);start=int(z['start_unix'])
    def tm(index):return pd.to_datetime(start+int(index)*3600,unit='s',utc=True).strftime('%Y-%m-%d %H UTC')
    for part in ['train',0,1,2]:
        train=part=='train';prefix='train' if train else 'test'
        algorithms=ALGS if train else ALGS+['persistence']
        truth=z[prefix+'_truth'] if train else z['test_truth'][part]
        truth=truth.reshape(DIMS,order='F')
        fields={a:(z[prefix+'_'+a] if train else z[prefix+'_'+a][part]).reshape(DIMS,order='F') for a in algorithms}
        names=['Observed']+[AN.get(a,a.title()) for a in algorithms]+[AN.get(a,a.title())+' error' for a in algorithms]
        columns=len(names)
        fig,axs=plt.subplots(2,columns,figsize=(18 if not train else 15,6.3),layout='constrained')
        for row,level in enumerate([4,11]):
            values=[truth[:,:,level]]+[fields[a][:,:,level] for a in algorithms]
            errs=[fields[a][:,:,level]-truth[:,:,level] for a in algorithms]
            low=min(v.min() for v in values);high=max(v.max() for v in values)
            lim=max(abs(v).max() for v in errs)
            if not train:
                # Fixed scales across all three test dates permit visual comparison.
                layer=slice(level*NXY,(level+1)*NXY)
                alltemps=[z['test_'+a][:,layer] for a in ['truth']+algorithms]
                low=min(v.min() for v in alltemps);high=max(v.max() for v in alltemps)
                lim=max(abs(z['test_'+a][:,layer]-z['test_truth'][:,layer]).max() for a in algorithms)
            for col,(label,field) in enumerate(zip(names,values+errs)):
                ax=axs[row,col];error=col>=len(values)
                im=ax.pcolormesh(LON,LAT,field,cmap='RdBu_r' if error else 'viridis',
                                 vmin=-lim if error else low,vmax=lim if error else high,shading='auto',rasterized=True)
                land(ax);ax.tick_params(labelsize=7);ax.set_xlabel('Longitude E',fontsize=8);ax.set_ylabel('Latitude N',fontsize=8)
                ax.set_title(f'{label}\n{PRESS[level]} hPa',fontsize=9)
                if col==len(values)-1:tempim=im
            fig.colorbar(tempim,ax=axs[row,:len(values)].tolist(),label='Temperature / K',shrink=.72,pad=.025)
            fig.colorbar(im,ax=axs[row,len(values):].tolist(),label='Estimate minus observed / K',shrink=.72,pad=.025)
        if train:
            label=f'{season} | final training {n//24}d | ER3 r={r} | fitted reconstruction | {tm(z["train_index"])}'
            name=f'{season}_train_window_snapshot'
        else:
            day=[1,7,13][part];label=f'{season} | ER3 r={r} | origin day {day}: {tm(z["test_origins"][part])}\n24h forecast target: {tm(z["test_targets"][part])}'
            name=f'{season}_test_window_day{day:02d}'
        fig.suptitle(label,fontsize=12);save(fig,name)
    maps=np.load(ROOT/f'results/{season}/train_test_maps.npz')
    keys=[('representation','train','cpca_ls'),('representation','train','eof'),('24h','test','cpca_ls'),('24h','test','eof'),('24h','test','persistence')]
    labels=['Training reconstruction\ncPCA+LS','Training reconstruction\nEOF','Test 24h forecast\ncPCA+LS','Test 24h forecast\nEOF','Test 24h forecast\nPersistence']
    fig,axs=plt.subplots(2,5,figsize=(15,6.2),layout='constrained')
    # Shared scale over methods, splits and both plotted pressure levels.
    vmax=max(maps['__'.join(k)][:,:,[4,11]].max() for k in keys)
    for row,level in enumerate([4,11]):
        for ax,key,label in zip(axs[row],keys,labels):
            im=ax.pcolormesh(LON,LAT,maps['__'.join(key)][:,:,level],vmin=0,vmax=vmax,cmap='magma',shading='auto',rasterized=True)
            land(ax);ax.set_title(label+f' | {PRESS[level]} hPa',fontsize=9);ax.tick_params(labelsize=7)
    fig.colorbar(im,ax=list(axs.flat),label='Local temporal RMSE / K; common scale',shrink=.8)
    fig.suptitle(f'{season} | ER3 r={r} | train: all {n} hours; test: all 52 +24h targets\nTraining reconstruction and test forecasting are different tasks',fontsize=12)
    save(fig,f'{season}_train_test_rmse_maps')


def assemble():
    metrics=pd.concat([pd.read_csv(ROOT/f'results/{s}/train_test_metrics.csv') for s in SEASONS],ignore_index=True)
    metrics.to_csv(TAB/'train_test_metrics.csv',index=False)
    def vals(task,part,a,metric):
        return metrics[(metrics.task==task)&(metrics.split==part)&(metrics.algorithm==a)].set_index('season').loc[SEASONS,metric].to_numpy()
    fig,axs=plt.subplots(1,2,figsize=(12.5,4.5),layout='constrained')
    for ax,part in zip(axs,['train','test']):
        for j,a in enumerate(ALGS):
            b=ax.bar(np.arange(4)+(j-.5)*.34,vals('representation',part,a,'weighted_R2'),.34,label=AN[a],color=COL[a]);ax.bar_label(b,fmt='%.3f',padding=3)
        ax.set(xticks=range(4),xticklabels=SEASONS,ylim=(0,1.12),title=('Training: fitted reconstruction' if part=='train' else 'Test: observed-target representation'),ylabel='Area-weighted anomaly R-squared');ax.legend();ax.grid(axis='y',alpha=.2)
    fig.suptitle('Same final training dictionary/background on both splits; test coefficients use observed targets')
    save(fig,'train_test_r2')
    fig,axs=plt.subplots(1,2,figsize=(14,5),layout='constrained')
    for ax,task in zip(axs,['representation','24h']):
        algs=ALGS if task=='representation' else ALGS+['persistence'];nc=2*len(algs);width=.8/nc
        for j,(a,part) in enumerate((a,p) for a in algs for p in ['train','test']):
            b=ax.bar(np.arange(4)+(j-(nc-1)/2)*width,vals(task,part,a,'weighted_RMSE_K'),width,
                     label=AN.get(a,a.title())+' '+part,color=COL[a],alpha=.55 if part=='train' else 1,hatch='//' if part=='train' else None)
            ax.bar_label(b,fmt='%.2f',padding=2,fontsize=6,rotation=90)
        ax.set(xticks=range(4),xticklabels=SEASONS,ylabel='Area-weighted RMSE / K',title='Reconstruction / representation: all hours' if task=='representation' else '24h errors: fitted training vs out-of-sample test')
        ax.set_ylim(0,metrics[(metrics.task==task)].weighted_RMSE_K.max()*1.24);ax.legend(ncol=2,fontsize=8,loc='upper left');ax.grid(axis='y',alpha=.2)
    fig.suptitle('Training errors are fitted-sample diagnostics; each panel uses the same task on both splits')
    save(fig,'train_test_rmse')
    for s in SEASONS:plot_snapshots(s)
    snapshot_rows=[]
    for s in SEASONS:
        z=np.load(ROOT/f'results/{s}/train_test_snapshots.npz')
        losses=pd.read_csv(ROOT/f'results/{s}/origin_losses.csv')
        for part in ['train',0,1,2]:
            train=part=='train';prefix='train' if train else 'test'
            truth=z['train_truth'] if train else z['test_truth'][part]
            for a in (ALGS if train else ALGS+['persistence']):
                estimate=z[prefix+'_'+a] if train else z[prefix+'_'+a][part]
                mse=float(W@((estimate-truth)**2))
                if not train:
                    origin=int(z['start_unix']+z['test_origins'][part]*3600)
                    old=losses[(losses.algorithm==a)&losses.selector.isin(['ER3','baseline'])&(losses.horizon==24)&(losses.origin_unix==origin)].iloc[0]
                    np.testing.assert_allclose(mse,old.weighted_MSE_K2,atol=1e-8,rtol=1e-10)
                snapshot_rows.append(dict(season=s,split=prefix,day=0 if train else [1,7,13][part],algorithm=a,
                    weighted_RMSE_K=np.sqrt(mse),index=int(z['train_index'] if train else z['test_targets'][part])))
    pd.DataFrame(snapshot_rows).to_csv(TAB/'train_test_snapshots.csv',index=False)
    # Section 21 must equal the RMS (not arithmetic mean) of Section 27 points.
    daily=pd.read_csv(TAB/'daily_24h.csv');fore=pd.read_csv(TAB/'forecast_24h.csv');rows=[]
    for s in SEASONS:
        for a in ALGS+['persistence']:
            q=daily[(daily.season==s)&(daily.algorithm==a)].sort_values('day')
            old=fore[(fore.season==s)&(fore.algorithm==a)&fore.selector.isin(['ER3','baseline'])].iloc[0]
            rms=np.sqrt(np.mean(q.RMSE.to_numpy()**2));np.testing.assert_allclose(rms,old.weighted_RMSE_K,rtol=1e-12)
            rows.append(dict(season=s,algorithm=a,first6_RMSE=np.sqrt(np.mean(q.RMSE.to_numpy()[:6]**2)),
                last7_RMSE=np.sqrt(np.mean(q.RMSE.to_numpy()[6:]**2)),pooled_RMSE=rms,arithmetic_daily_RMSE=q.RMSE.mean(),
                n_days=len(q),days_better_than_persistence=int((q.skill>0).sum()) if a!='persistence' else 0))
    pd.DataFrame(rows).to_csv(TAB/'daily_aggregation_check.csv',index=False)
    checks=[json.loads((ROOT/f'check/train_test_{s}.json').read_text()) for s in SEASONS]
    assert all(c['status']=='PASS' for c in checks)
    audit=dict(status='PASS',checks=checks,metric_rows=len(metrics),new_figures=22,
               daily_aggregation='Section 21 equals RMS of all 13 daily RMSE values; 4 origins per day',
               fitted_training_24h_warning='Full training-window background/basis/rank/AR use all training observations; this is not a causal training backtest.')
    (ROOT/'check/train_test.json').write_text(json.dumps(audit,indent=2)+'\n')
    print('TRAIN_TEST_ATLAS_COMPLETE',flush=True)


if __name__=='__main__':
    if len(sys.argv)>1:
        for season in sys.argv[1:]:score(season)
    else:assemble()
