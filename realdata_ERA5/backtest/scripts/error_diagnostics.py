"""Post-fit diagnostics on the exact forecast targets; no model selection.

Unweighted joint LS has an exact orthogonal error decomposition. The area-
weighted decomposition includes its cross term, which must not be dropped.
"""
import json
import numpy as np
import pandas as pd
from score_backtest import ROOT,P,read_model,make_design

rows=[];audits=[]
for s in P['seasons']:
    season=s['season'];meta=json.loads((ROOT/'cache'/season/'metadata.json').read_text());m=read_model(season,'final');arc=np.load(ROOT/'results'/season/'forecast_factors.npz');oo=arc['origins'];targets=arc['targets'];n=len(oo);d=meta['d']
    raw=np.memmap(ROOT/'cache'/season/'temperature.bin',dtype='<f4',mode='r',shape=(s['total_n'],d))
    design=make_design(targets.ravel(),meta,m);w=np.cos(np.deg2rad(np.tile(np.arange(15,55.01,.25),281*12)));w/=w.sum()
    sums={a+'__'+sel:np.zeros((2,6)) for a in P['algorithms'] for sel in P['selectors']}
    for lo in range(0,d,8192):
        sl=slice(lo,min(lo+8192,d));y=(np.asarray(raw[:,sl][targets.ravel()],dtype=float)-design@m['background'][sl].T).reshape(n,2,-1)
        for a in P['algorithms']:
            for sel in P['selectors']:
                key=a+'__'+sel;r=m['rank_value'] if sel=='ER3' else int(sel[1:]);v=m['cp_basis'][sl,:r] if a=='cpca_ls' else m['eof_basis'][sl,:r]
                actual=arc[key+'__scores'][targets.ravel()].reshape(n,2,r);pred=arc[key+'__pred']
                e=y-(actual.reshape(-1,r)@v.T).reshape(n,2,-1)
                dyn=((actual-pred).reshape(-1,r)@v.T).reshape(n,2,-1)
                terms=[e*e,dyn*dyn,2*e*dyn]
                for j,z in enumerate(terms):
                    sums[key][:,j]+=(z@w[sl]).sum(axis=0)/n
                    sums[key][:,j+3]+=z.sum(axis=(0,2))/(n*d)
    reference=pd.read_csv(ROOT/'results'/season/'forecast_metrics.csv');max_error=0;max_cross=0
    for a in P['algorithms']:
        for sel in P['selectors']:
            key=a+'__'+sel;r=m['rank_value'] if sel=='ER3' else int(sel[1:])
            for j,h in enumerate([6,24]):
                q=sums[key][j];actual=reference[(reference.algorithm==a)&(reference.selector==sel)&(reference.horizon==h)].iloc[0]
                max_error=max(max_error,float(abs(q[:3].sum()-actual.weighted_MSE_K2)));max_cross=max(max_cross,float(abs(q[5])))
                rows.append(dict(season=season,algorithm=a,selector=sel,rank=r,horizon=h,representation_MSE_W=q[0],dynamics_MSE_W=q[1],cross_term_W=q[2],total_MSE_W=q[:3].sum(),representation_MSE=q[3],dynamics_MSE=q[4],cross_term=q[5],total_MSE=q[3:].sum(),unweighted_representation_fraction=q[3]/q[3:].sum()))
    assert max_error<1e-8 and max_cross<1e-8
    audits.append(dict(season=season,weighted_decomposition_error=max_error,unweighted_cross_term_abs=max_cross))
    # Deterministic single-event display: seventh test day's 00 UTC origin, +24h.
    oi=24;t=int(targets[oi,1]);origin=int(oo[oi]);ix=np.arange(d).reshape(12,281,161)
    snap=dict(origin_unix=meta['start_unix']+origin*3600,target_unix=meta['start_unix']+t*3600,latitude=np.arange(15,55.01,.25),longitude=np.arange(70,140.01,.25),pressure=np.array([200,500]))
    des=make_design(np.array([t]),meta,m)[0]
    for level in [200,500]:
        lev=P['data']['pressure_hpa'].index(level);ids=ix[lev].ravel();truth=np.asarray(raw[t,ids],dtype=float);bg=m['background'][ids]@des
        snap[f'truth_{level}']=truth.reshape(281,161).T;snap[f'persistence_error_{level}']=(raw[origin,ids]-truth).reshape(281,161).T
        for a,basis in [('cpca_ls','cp_basis'),('eof','eof_basis')]:
            pred=bg+m[basis][ids,:m['rank_value']]@arc[a+'__ER3__pred'][oi,1];snap[f'{a}_error_{level}']=(pred-truth).reshape(281,161).T
    np.savez_compressed(ROOT/'results'/season/'snapshot.npz',**snap)
    print('DIAGNOSTICS',season,max_error,max_cross,flush=True)
pd.DataFrame(rows).to_csv(ROOT/'tables/error_decomposition.csv',index=False)
(ROOT/'validation/error_decomposition.json').write_text(json.dumps(dict(status='PASS',checks=audits),indent=2)+'\n')
(ROOT/'diagnostic_note.json').write_text(json.dumps(dict(purpose='Post-fit explanation only; no change to models, tuning, splits, or primary scores',matched_targets='Same 52 origins and 6h/24h targets',decomposition='unweighted orthogonal LS; weighted includes cross term',snapshot='Fixed origin index 24 = seventh test day 00 UTC; 24h forecast; 200 and 500 hPa'),indent=2)+'\n')
