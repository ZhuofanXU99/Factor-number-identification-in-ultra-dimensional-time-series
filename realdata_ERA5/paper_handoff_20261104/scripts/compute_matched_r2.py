"""Recompute representation and 24h persistence on exactly the same test targets.

Requires the original complete_data_review directory; no fits or choices change.
Run: OPENBLAS_NUM_THREADS=4 python scripts/compute_matched_r2.py --source ../complete_data_review
"""
import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parents[1]

def main(source):
    spec=importlib.util.spec_from_file_location('original_scoring',source/'scripts/score_updated.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    weights=np.tile(np.cos(np.deg2rad(np.arange(15,55.01,.25))),281*12);weights/=weights.sum()
    protocol=json.loads((source/'protocol.json').read_text());rows=[];checks=[]
    fore=pd.read_csv(source/'tables/forecast_24h.csv');de=pd.read_csv(source/'tables/forecast_decomposition.csv')
    for s in protocol['seasons']:
        name=s['season'];m=module.read_model(name,'final');n=m['n'];r=m['rank_value']
        meta=json.loads((source/f'cache/{name}/metadata.json').read_text());d=meta['d']
        raw=np.memmap(meta['binary_path'],dtype='<f4',mode='r',offset=meta['offset_hours']*d*4,shape=(s['total_n'],d))
        z=np.load(source/f'results/{name}/forecast_factors.npz');origins=z['origins'];targets=origins+24
        des=module.make_design(targets,meta,m);no=len(origins);assert no==52
        keys=['cpca_ls_representation','eof_representation','cpca_ls_24h','eof_24h','persistence_24h']
        losses={key:np.zeros(no) for key in keys};energy=np.zeros(no)
        for lo in range(0,d,8192):
            sl=slice(lo,min(d,lo+8192));truth=np.asarray(raw[:,sl][targets],dtype=np.float64)
            bg=des@m['background'][sl].T;energy+=((truth-bg)**2)@weights[sl]
            persistence=np.asarray(raw[:,sl][origins],dtype=np.float64)
            losses['persistence_24h']+=((persistence-truth)**2)@weights[sl]
            for a,basiskey in [('cpca_ls','cp_basis'),('eof','eof_basis')]:
                basis=m[basiskey][sl,:r]
                representation=z[a+'__ER3__scores'][targets]@basis.T+bg
                prediction=z[a+'__ER3__pred'][:,1]@basis.T+bg
                losses[a+'_representation']+=((representation-truth)**2)@weights[sl]
                losses[a+'_24h']+=((prediction-truth)**2)@weights[sl]
        errors=[]
        for key in keys:
            a='persistence' if key.startswith('persistence') else key.rsplit('_',1)[0]
            task='representation' if key.endswith('representation') else '24h'
            mse=float(losses[key].mean());den=float(energy.mean());r2=1-mse/den
            row=dict(season=name,season_label={'MAM':'Spring','JJA':'Summer','SON':'Autumn','DJF':'Winter'}[name],
                algorithm=a,task=task,n_targets=no,rank=r if a!='persistence' else 0,
                weighted_MSE_K2=mse,background_MSE_K2=den,weighted_RMSE_K=np.sqrt(mse),weighted_R2=r2,
                first_target_utc=str(pd.to_datetime(meta['start_unix']+targets[0]*3600,unit='s',utc=True)),
                last_target_utc=str(pd.to_datetime(meta['start_unix']+targets[-1]*3600,unit='s',utc=True)),
                role='uses target observation to estimate coefficients' if task=='representation' else 'causal 24h prediction')
            rows.append(row)
            if task=='24h':
                old=fore[(fore.season==name)&(fore.algorithm==a)&fore.selector.isin(['ER3','baseline'])].iloc[0]
                np.testing.assert_allclose([mse,r2],[old.weighted_MSE_K2,old.anomaly_R2],atol=1e-8,rtol=1e-10)
                errors.append(abs(mse-old.weighted_MSE_K2))
            else:
                q=de[(de.season==name)&(de.algorithm==a)].sort_values('origin_unix')
                np.testing.assert_allclose(losses[key],q.representation_MSE,atol=1e-8,rtol=1e-10)
                np.testing.assert_allclose(energy,q.background_MSE,atol=1e-8,rtol=1e-10)
                errors.append(float(np.max(abs(losses[key]-q.representation_MSE))))
        for a in ['cpca_ls','eof']:
            # With one denominator, R2 ordering and persistence skill ordering agree.
            rr=1-losses[a+'_24h'].mean()/energy.mean();rp=1-losses['persistence_24h'].mean()/energy.mean()
            skill=1-losses[a+'_24h'].mean()/losses['persistence_24h'].mean()
            np.testing.assert_allclose((rr-rp)/(1-rp),skill,rtol=1e-11,atol=1e-11)
        checks.append(dict(season=name,status='PASS',n_targets=no,max_difference_from_existing_K2=max(errors)))
        print(name,[(v['task'],v['algorithm'],round(v['weighted_R2'],6)) for v in rows if v['season']==name],flush=True)
    pd.DataFrame(rows).to_csv(OUT/'tables/matched_test_r2.csv',index=False)
    (OUT/'check/matched_r2.json').write_text(json.dumps(dict(status='PASS',checks=checks,
        interpretation='Test representation uses target observations; persistence and AR24h are forecasts. Same52targets and frozen-background denominator for all.'),indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);main(p.parse_args().source.resolve())
