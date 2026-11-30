"""Kelvin-relative snapshot percentages, paired with the original K maps.

No fitting or selection: use the exact saved training and test snapshots.
Ratio=100*estimate/truth; signed error=100*(estimate-truth)/truth.
Both are relative to absolute temperature, not anomaly R2 or accuracy.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import FuncFormatter
from make_assets import ROOT,SEASONS,ALGS,AN,LAT,LON,PRESS,DIMS,W,land,save

NXY=len(LAT)*len(LON)


def main():
    rows=[];scales=[];sources={};max_identity_error=0.;min_temperature=np.inf
    existing=pd.read_csv(ROOT/'tables/train_test_snapshots.csv')
    for season in SEASONS:
        path=ROOT/f'results/{season}/train_test_snapshots.npz'
        sources[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
        with np.load(path) as z:
            z={k:z[k] for k in z.files}
        frames=[]
        for part in ['train',0,1,2]:
            train=part=='train';split='train' if train else 'test'
            day=0 if train else [1,7,13][part]
            truth=z['train_truth'] if train else z['test_truth'][part]
            min_temperature=min(min_temperature,float(truth.min()))
            assert np.isfinite(truth).all() and np.all(truth>0), 'Kelvin denominator must be positive'
            algorithms=ALGS if train else ALGS+['persistence']
            frame=dict(split=split,day=day,algorithms=algorithms,ratio={},error={},part=part)
            for a in algorithms:
                estimate=z[split+'_'+a] if train else z[split+'_'+a][part]
                ratio=100*estimate/truth;error=100*(estimate-truth)/truth
                assert np.isfinite(ratio).all() and np.isfinite(error).all()
                max_identity_error=max(max_identity_error,float(abs(ratio-100-error).max()))
                np.testing.assert_allclose(ratio-100,error,atol=5e-14,rtol=1e-11)
                np.testing.assert_allclose(truth*(1+error/100),estimate,atol=1e-10,rtol=1e-13)
                # A field transformed to percent must recover the existing K metric.
                rmse=np.sqrt(W@((error*truth/100)**2))
                old=existing[(existing.season==season)&(existing.split==split)&(existing.day==day)&(existing.algorithm==a)].iloc[0]
                np.testing.assert_allclose(rmse,old.weighted_RMSE_K,atol=1e-10,rtol=1e-12)
                frame['ratio'][a]=ratio.reshape(DIMS,order='F');frame['error'][a]=error.reshape(DIMS,order='F')
                for level in [None,4,11]:
                    sl=slice(None) if level is None else slice(level*NXY,(level+1)*NXY)
                    w=W[sl].copy();w/=w.sum();e=error[sl]
                    rows.append(dict(season=season,split=split,day=day,algorithm=a,
                        pressure_hpa='all12' if level is None else int(PRESS[level]),
                        weighted_ratio_pct=float(w@ratio[sl]),weighted_signed_error_pct=float(w@e),
                        weighted_MAPE_pct=float(w@abs(e)),weighted_RMSPE_pct=float(np.sqrt(w@(e**2))),
                        weighted_RMSE_K=float(np.sqrt(w@((estimate[sl]-truth[sl])**2))),
                        min_error_pct=float(e.min()),max_error_pct=float(e.max())))
            frames.append(frame)
        # Every model, training and all test dates share a scale per season/level.
        limits={level:max(float(abs(f['error'][a][:,:,level]).max()) for f in frames for a in f['algorithms']) for level in [4,11]}
        for level,lim in limits.items():
            scales.append(dict(season=season,pressure_hpa=int(PRESS[level]),error_min=-lim,error_max=lim,
                               ratio_min=100-lim,ratio_max=100+lim,scope='training plus test days1/7/13; all methods; no clipping'))
        for frame in frames:
            algs=frame['algorithms'];na=len(algs);fig,axs=plt.subplots(2,2*na,figsize=(15,6.2),layout='constrained')
            for row,level in enumerate([4,11]):
                lim=max(limits[level],1e-12)
                for col,a in enumerate(algs):
                    for kind,offset,center in [('ratio',0,100),('error',na,0)]:
                        ax=axs[row,col+offset];norm=TwoSlopeNorm(vmin=center-lim,vcenter=center,vmax=center+lim)
                        im=ax.pcolormesh(LON,LAT,frame[kind][a][:,:,level],cmap='RdBu_r',norm=norm,shading='auto',rasterized=True)
                        land(ax);ax.set_title(AN.get(a,'Persistence')+(' / observed' if kind=='ratio' else ' signed error')+f'\n{PRESS[level]} hPa',fontsize=10)
                        ax.tick_params(labelsize=7);ax.set_xlabel('Longitude E',fontsize=8);ax.set_ylabel('Latitude N',fontsize=8)
                        if kind=='ratio':ratioim=im
                        else:errorim=im
                cb=fig.colorbar(ratioim,ax=axs[row,:na].tolist(),label='Estimate / observed (%) | exact = 100',shrink=.8,pad=.025)
                cb.formatter=FuncFormatter(lambda x,pos:f'{x:.1f}%');cb.update_ticks()
                cb=fig.colorbar(errorim,ax=axs[row,na:].tolist(),label='(Estimate - observed) / observed (%)',shrink=.8,pad=.025)
                cb.formatter=FuncFormatter(lambda x,pos:f'{x:+.1f}%');cb.update_ticks()
            def tm(i):return pd.to_datetime(int(z['start_unix'])+int(i)*3600,unit='s',utc=True).strftime('%Y-%m-%d %H UTC')
            if frame['split']=='train':
                title=f'{season} | final training {int(z["train_n"])//24}d | ER3 r={int(z["rank"])} | {tm(z["train_index"])}'
                name=f'{season}_train_window_percent'
            else:
                part=frame['part'];title=f'{season} | ER3 r={int(z["rank"])} | origin day {frame["day"]}: {tm(z["test_origins"][part])}\n+24h target: {tm(z["test_targets"][part])}'
                name=f'{season}_test_window_day{frame["day"]:02d}_percent'
            fig.suptitle(title+'\nKelvin-relative ratios; red = warmer, blue = colder; these percentages are not R-squared',fontsize=11)
            save(fig,name);print('PERCENTAGE_FIGURE',name,flush=True)
    df=pd.DataFrame(rows);assert len(df)==132
    df.to_csv(ROOT/'tables/snapshot_percentages.csv',index=False)
    pd.DataFrame(scales).to_csv(ROOT/'tables/percentage_color_scales.csv',index=False)
    audit=dict(status='PASS',new_figures=16,metric_rows=len(df),snapshot_model_pairs=44,
        minimum_true_temperature_K=min_temperature,ratio_error_identity_max_error_pct=max_identity_error,
        sources=sources,checks=['Strictly positive Kelvin denominators; no clipping or epsilon denominator',
        'Ratio minus100 equals signed percentage error','Percentage fields recover original estimates and snapshot K RMSE',
        'Same saved snapshots as previous pages; all training/test dates and methods share per-season/level scales'],
        ratio_definition='100*T_estimate_K/T_observed_K',signed_error_definition='100*(T_estimate_K-T_observed_K)/T_observed_K',
        MAPE_definition='Area-weighted mean absolute local percentage error;12levels equal for all12',
        RMSPE_definition='sqrt(area-weighted mean squared local percentage error); not RMSE/mean_temperature',
        interpretation='Absolute-temperature ratio; not variance explained, accuracy probability, or fraction of anomaly recovered')
    (ROOT/'check/percentages.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2)+'\n')
    print('PERCENTAGE_ATLAS_COMPLETE',flush=True)


if __name__=='__main__':main()
