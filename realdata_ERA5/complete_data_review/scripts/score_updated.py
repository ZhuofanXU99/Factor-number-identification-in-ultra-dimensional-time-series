"""Training-only AR selection, frozen-model rolling forecasts, field scoring.

All arrays are time x space/factor. Raw float32 values are promoted to double.
Validation is completed and saved before any final-phase target is scored.
"""
from pathlib import Path
import json, sys, hashlib
import numpy as np
import pandas as pd
import h5py

ROOT=Path(__file__).resolve().parents[1]
P=json.loads((ROOT/'protocol.json').read_text())
SELECTORS=P['selectors'];ALGS=P['algorithms'];HORIZONS=[6,24]  # 6h retained only for an auxiliary compatibility check

def read_model(season,phase):
    folder=ROOT/'results'/season/phase
    assert (folder/'complete.json').exists()
    with h5py.File(folder/'model.mat') as f:
        out={k:np.asarray(v).T for k,v in f.items() if not k.startswith('#')}
    for k in ['rank_value','reference_origin','reference_center','reference_scale']:
        out[k]=float(out[k].item())
    out['rank_value']=int(out['rank_value'])
    out['n']=out['eof_scores'].shape[1]
    return out

def make_design(indices,meta,model):
    seconds=meta['start_unix']+np.asarray(indices)*3600
    u=((seconds-model['reference_origin'])/3600-model['reference_center'])/model['reference_scale']
    hour=(seconds//3600)%24
    return np.column_stack([np.ones(len(indices)),u,np.cos(2*np.pi*hour/24),np.sin(2*np.pi*hour/24),np.cos(4*np.pi*hour/24),np.sin(4*np.pi*hour/24)])

def origins(start,end):
    o=np.arange(start,end-max(HORIZONS),P['forecast']['origin_step_hours'])
    assert len(o)>0 and np.all(o+max(HORIZONS)<end)
    return o

def fit_ar(F,p,ridge):
    n,r=F.shape;mu=F.mean(axis=0);scale=F.std(axis=0);constant=scale<=np.finfo(float).eps*np.maximum(1,np.abs(F).max(axis=0))
    scale[constant]=1;z=(F-mu)/scale;betas=np.zeros((r,p+1));radius=np.zeros(r)
    for j in range(r):
        if constant[j]:continue
        D=np.column_stack([np.ones(n-p)]+[z[p-k:n-k,j] for k in range(1,p+1)])
        y=z[p:,j];pen=np.diag([0.]+[ridge]*p)
        beta=np.linalg.solve(D.T@D/(n-p)+pen,D.T@y/(n-p));betas[j]=beta
        radius[j]=np.max(np.abs(np.roots(np.r_[1.,-beta[1:]])))
    return dict(mu=mu,scale=scale,beta=betas,p=p,ridge=ridge,radius=radius,constant=constant)

def predict(ar,F,oo):
    p=ar['p'];hist=np.stack([F[oo-k] for k in range(p)],axis=1)
    hist=(hist-ar['mu'])/ar['scale'];pred=[]
    for h in range(1,max(HORIZONS)+1):
        next_=ar['beta'][:,0]+np.einsum('opr,rp->or',hist,ar['beta'][:,1:],optimize=True)
        hist=np.concatenate([next_[:,None,:],hist[:,:-1,:]],axis=1)
        if h in HORIZONS:pred.append(next_*ar['scale']+ar['mu'])
    out=np.stack(pred,axis=1)
    assert np.isfinite(out).all()
    return out

def projected(raw,meta,m,end):
    """Project only evaluation data up to end; retain train-only factors."""
    n=m['n'];R=m['cp_basis'].shape[1];ne=end-n;d=meta['d']
    cross={a:np.zeros((ne,R)) for a in ALGS};weighted_cross={a:np.zeros((ne,R)) for a in ALGS}
    wg={a:np.zeros((R,R)) for a in ALGS};en=np.zeros(ne);unweighted_en=np.zeros(ne)
    lat=np.tile(np.arange(15,55.01,.25),281*12);w=np.cos(np.deg2rad(lat));w/=w.sum()
    design=make_design(np.arange(n,end),meta,m)
    for lo in range(0,d,8192):
        sl=slice(lo,min(d,lo+8192));y=np.asarray(raw[n:end,sl],dtype=np.float64)-design@m['background'][sl].T
        en+=(y*y)@w[sl];unweighted_en+=np.sum(y*y,axis=1)
        for a,key in [('cpca_ls','cp_basis'),('eof','eof_basis')]:
            v=m[key][sl];cross[a]+=y@v;weighted_cross[a]+=(y*w[sl])@v;wg[a]+=v.T@(w[sl,None]*v)
    factors={};ranks={sel:(m['rank_value'] if sel=='ER3' else int(sel[1:])) for sel in SELECTORS}
    for a in ALGS:
        for sel,r in ranks.items():
            if a=='cpca_ls':
                g=m['Gcp'][:r,:r];train=np.linalg.solve(g,m['cp_cross'][:r]).T;future=np.linalg.solve(g,cross[a][:,:r].T).T
            else:train=m['eof_scores'][:r].T;future=cross[a][:,:r]
            factors[a,sel]=np.vstack([train,future])
    return dict(factors=factors,ranks=ranks,cross=cross,wcross=weighted_cross,wg=wg,energy=en,unweighted_energy=unweighted_en,weights=w)

def quadratic_loss(pred,oo,h,m,z,a):
    r=pred.shape[-1];ix=oo+h-m['n'];v=pred
    losses=z['energy'][ix]-2*np.sum(v*z['wcross'][a][ix,:r],axis=1)+np.einsum('oi,ij,oj->o',v,z['wg'][a][:r,:r],v)
    assert losses.min()>-1e-8
    return np.maximum(0,losses)

def choose_parameters(season,s,raw,meta):
    m=read_model(season,'development');assert m['n']==s['train_n']
    z=projected(raw,meta,m,s['final_n']);oo=origins(s['train_n'],s['final_n']);rows=[];chosen={}
    for a in ALGS:
        for sel in SELECTORS:
            F=z['factors'][a,sel];candidates=[]
            for p in P['forecast']['ar_orders']:
                for ridge in P['forecast']['ridge']:
                    ar=fit_ar(F[:m['n']],p,ridge);stable=bool(np.max(ar['radius'],initial=0)<1)
                    row=dict(season=season,algorithm=a,selector=sel,rank=z['ranks'][sel],ar_order=p,ridge=ridge,max_spectral_radius=float(ar['radius'].max(initial=0)),stable=stable,n_origins=len(oo))
                    if stable:
                        pred=predict(ar,F,oo);losses=[quadratic_loss(pred[:,j],oo,h,m,z,a).mean() for j,h in enumerate(HORIZONS)]
                        row.update(validation_MSE=float(losses[1]),RMSE_6h=float(np.sqrt(losses[0])),RMSE_24h=float(np.sqrt(losses[1])))
                        candidates.append(row)
                    else:row.update(validation_MSE=np.nan,RMSE_6h=np.nan,RMSE_24h=np.nan)
                    rows.append(row)
            assert candidates,f'No stable candidate: {season}/{a}/{sel}'
            best=min(candidates,key=lambda q:(q['validation_MSE'],q['ar_order'],-q['ridge']));chosen[a+'__'+sel]=best
            print('SELECT',season,a,sel,'r',best['rank'],'p',best['ar_order'],'ridge',best['ridge'],flush=True)
    pd.DataFrame(rows).to_csv(ROOT/'results'/season/'validation_grid.csv',index=False)
    (ROOT/'results'/season/'chosen_parameters.json').write_text(json.dumps(chosen,indent=2)+'\n')
    return chosen

def evaluate(season,s,raw,meta,chosen):
    m=read_model(season,'final');assert m['n']==s['final_n'];n=m['n'];end=s['total_n'];d=meta['d'];nt=end-n
    z=projected(raw,meta,m,end);w=z['weights'];oo=origins(n,end);no=len(oo);target=oo[:,None]+np.array(HORIZONS)[None,:]
    assert np.all(target>oo[:,None])
    models={};archive=dict(origins=oo,targets=target,origin_unix=meta['start_unix']+oo*3600,horizons=np.array(HORIZONS))
    for a in ALGS:
        for sel in SELECTORS:
            key=a+'__'+sel;q=chosen[key];F=z['factors'][a,sel];r=z['ranks'][sel];ar=fit_ar(F[:n],q['ar_order'],q['ridge']);pred=predict(ar,F,oo)
            # Post-refit instability is exposed; it never changes selected settings.
            models[key]=dict(algorithm=a,selector=sel,rank=r,ar=ar,pred=pred,F=F,basis=m['cp_basis'] if a=='cpca_ls' else m['eof_basis'])
            for k in ['mu','scale','beta','radius']:archive[key+'__'+k]=ar[k]
            archive[key+'__p']=ar['p'];archive[key+'__ridge']=ar['ridge'];archive[key+'__pred']=pred;archive[key+'__scores']=F
    folder=ROOT/'results'/season
    np.savez_compressed(folder/'forecast_factors.npz',**archive)
    allkeys=list(models)+['persistence','seasonal24','background']
    mse={k:np.zeros((no,2)) for k in allkeys};mae={k:np.zeros((no,2)) for k in allkeys}
    level_sse={k:np.zeros((2,12)) for k in allkeys};level_sae={k:np.zeros((2,12)) for k in allkeys}
    map_sse={k:np.zeros((2,161*281)) for k in allkeys}
    repr_se={k:0. for k in models};repr_use={k:0. for k in models};repr_maps={k:np.zeros(161*281) for k in models};repr_levels={k:np.zeros(12) for k in models}
    sample_rows=np.array([0,10000,45240,45241,150000,300000,500000,d-1]);samples={k:np.zeros((no,2,len(sample_rows))) for k in allkeys}
    sample_truth=np.asarray(raw[target.ravel()][:,sample_rows]).reshape(no,2,-1)
    # Avoid fancy-indexing full raw matrices inside the spatial loop.
    dt=make_design(target.ravel(),meta,m);da=make_design(np.arange(n,end),meta,m)
    normal_error=0.;quad_error=0.;repr_normal=0.
    for lo in range(0,d,8192):
        hi=min(d,lo+8192);sl=slice(lo,hi);weight=w[sl];ids=np.arange(lo,hi);levels=ids//(161*281);cells=ids%(161*281)
        truth=np.asarray(raw[:,sl][target.ravel()],dtype=np.float64).reshape(no,2,-1)
        background=(dt@m['background'][sl].T).reshape(no,2,-1);y=truth-background
        observed=np.asarray(raw[:,sl][oo],dtype=np.float64)
        seasonal=np.asarray(raw[:,sl][(target-24).ravel()],dtype=np.float64).reshape(no,2,-1)
        yall=np.asarray(raw[n:end,sl],dtype=np.float64)-da@m['background'][sl].T
        mask=(sample_rows>=lo)&(sample_rows<hi)
        for key in allkeys:
            if key in models:
                model=models[key];r=model['rank'];v=model['basis'][sl,:r]
                pred=(model['pred'].reshape(-1,r)@v.T).reshape(no,2,-1)+background
                re=yall-model['F'][n:]@v.T;sse=(re*re).sum(axis=0)
                repr_se[key]+=float(sse@weight);repr_use[key]+=float(sse.sum());np.add.at(repr_maps[key],cells,sse)
                np.add.at(repr_levels[key],levels,sse*weight)
            elif key=='persistence':pred=np.broadcast_to(observed[:,None,:],truth.shape)
            elif key=='seasonal24':pred=seasonal
            else:pred=background
            err=pred-truth;se=err*err;ae=np.abs(err);mse[key]+=se@weight;mae[key]+=ae@weight
            for j in range(2):
                np.add.at(level_sse[key][j],levels,se[:,j].sum(axis=0)*weight)
                np.add.at(level_sae[key][j],levels,ae[:,j].sum(axis=0)*weight)
                np.add.at(map_sse[key][j],cells,se[:,j].sum(axis=0))
            if mask.any():samples[key][:,:,mask]=pred[:,:,sample_rows[mask]-lo]
        if lo//8192%16==0:print('SCORE',season,hi,'/',d,flush=True)
    metrics=[];origin_rows=[];level_rows=[];rep_rows=[];maps={}
    for key in allkeys:
        model=models.get(key);a=model['algorithm'] if model else key;sel=model['selector'] if model else 'baseline';r=model['rank'] if model else 0
        for j,h in enumerate(HORIZONS):
            mean=float(mse[key][:,j].mean());base=float(mse['persistence'][:,j].mean());bg=float(mse['background'][:,j].mean())
            row=dict(season=season,algorithm=a,selector=sel,rank=r,horizon=h,n_origins=no,weighted_MSE_K2=mean,weighted_RMSE_K=np.sqrt(mean),weighted_MAE_K=float(mae[key][:,j].mean()),skill_vs_persistence=1-mean/base,skill_vs_background=1-mean/bg,anomaly_R2=1-mean/bg,ar_order=model['ar']['p'] if model else 0,ridge=model['ar']['ridge'] if model else 0,max_spectral_radius=float(model['ar']['radius'].max(initial=0)) if model else 0)
            metrics.append(row)
            for i,o in enumerate(oo):origin_rows.append(dict(season=season,algorithm=a,selector=sel,rank=r,horizon=h,origin_unix=meta['start_unix']+int(o)*3600,target_unix=meta['start_unix']+int(o+h)*3600,weighted_MSE_K2=mse[key][i,j],weighted_MAE_K=mae[key][i,j]))
            for lev,pressure in enumerate(P['data']['pressure_hpa']):level_rows.append(dict(season=season,algorithm=a,selector=sel,rank=r,horizon=h,pressure_hpa=pressure,weighted_RMSE_K=np.sqrt(level_sse[key][j,lev]*12/no),weighted_MAE_K=level_sae[key][j,lev]*12/no))
            maps[key+f'__h{h}_sse']=map_sse[key][j].reshape(281,161).T
            if model:
                q=quadratic_loss(model['pred'][:,j],oo,h,m,z,a);quad_error=max(quad_error,float(np.max(np.abs(q-mse[key][:,j]))))
        if model:
            rep_rows.append(dict(season=season,algorithm=a,selector=sel,rank=r,n_hours=nt,weighted_RMSE_K=np.sqrt(repr_se[key]/nt),weighted_R2=1-repr_se[key]/z['energy'].sum(),R2=1-repr_use[key]/z['unweighted_energy'].sum()))
            maps[key+'__repr_sse']=repr_maps[key].reshape(281,161).T
    assert quad_error<1e-7,f'Quadratic/field mismatch {quad_error}'
    for a in ALGS:
        for sel in SELECTORS:
            F=z['factors'][a,sel];r=z['ranks'][sel]
            if a=='cpca_ls':err=np.linalg.norm(F[n:]@m['Gcp'][:r,:r]-z['cross'][a][:,:r])/max(1,np.linalg.norm(z['cross'][a][:,:r]));normal_error=max(normal_error,float(err))
    assert normal_error<1e-9
    for fname,rows in [('forecast_metrics.csv',metrics),('origin_losses.csv',origin_rows),('by_level.csv',level_rows),('representation_metrics.csv',rep_rows)]:pd.DataFrame(rows).to_csv(folder/fname,index=False)
    maps.update(latitude=np.arange(15,55.01,.25),longitude=np.arange(70,140.01,.25),n_origins=no,n_test_hours=nt)
    np.savez_compressed(folder/'spatial_errors.npz',**maps)
    np.savez_compressed(folder/'sample_predictions.npz',rows=sample_rows,truth=sample_truth,**samples)
    audit=dict(season=season,status='PASS',development_n=s['train_n'],final_n=n,final_rank=m['rank_value'],n_origins=no,first_origin_unix=int(meta['start_unix']+oo[0]*3600),last_target_unix=int(meta['start_unix']+target.max()*3600),all_forecasts_causal=bool(np.all(target>oo[:,None])),field_quadratic_max_error=quad_error,cp_normal_relative_error=normal_error,unstable_final_models=[k for k,v in models.items() if v['ar']['radius'].max(initial=0)>=1],protocol_sha256=hashlib.sha256((ROOT/'protocol.json').read_bytes()).hexdigest())
    (folder/'scoring_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print('COMPLETE',season,'rank',m['rank_value'],'origins',no,'check',quad_error,flush=True)

if __name__=='__main__':
    season=sys.argv[1];s=next(s for s in P['seasons'] if s['season']==season)
    meta=json.loads((ROOT/'cache'/season/'metadata.json').read_text());raw=np.memmap(meta['binary_path'],dtype='<f4',mode='r',offset=meta['offset_hours']*meta['d']*4,shape=(s['total_n'],meta['d']))
    chosen=choose_parameters(season,s,raw,meta)
    evaluate(season,s,raw,meta,chosen)
