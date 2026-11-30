"""Portable plots from included CSV and two-pressure-level snapshot arrays.

All displayed season names are Spring, Summer, Autumn, Winter. No refitting.
Run from anywhere: python scripts/make_paper_figures.py
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.patches import Rectangle,Polygon,Patch
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import FuncFormatter

ROOT=Path(__file__).resolve().parents[1];FIG=ROOT/'figures';TAB=ROOT/'tables'
S=['MAM','JJA','SON','DJF'];N={'MAM':'Spring','JJA':'Summer','SON':'Autumn','DJF':'Winter'}
A=['cpca_ls','eof'];AN={'cpca_ls':'CPCA+LS','eof':'EOF','persistence':'Persistence'}
C={'cpca_ls':'#ae4960','eof':'#217d96','persistence':'#424242'}
LAT=np.arange(15,55.01,.25);LON=np.arange(70,140.01,.25);PRESS=[200,500]
LAND=json.loads((ROOT/'plot_inputs/ne_110m_land.geojson').read_text(encoding='utf-8'))
P=json.loads((ROOT/'provenance/protocol.json').read_text(encoding='utf-8'));INDEX=[]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})

def save(fig,name,kind,**meta):
    for text in fig.findobj(match=matplotlib.text.Text):
        assert not any(code in text.get_text().split() for code in S),text.get_text()
    fig.savefig(FIG/f'{name}.png',dpi=200,bbox_inches='tight')
    fig.savefig(FIG/f'{name}.pdf',bbox_inches='tight');plt.close(fig)
    INDEX.append(dict(id=name,kind=kind,png=f'figures/{name}.png',pdf=f'figures/{name}.pdf',**meta))

def land(ax,fill=False):
    for feature in LAND['features']:
        g=feature['geometry'];polys=g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']]
        for poly in polys:
            a=np.asarray(poly[0])
            if fill:ax.add_patch(Polygon(a,facecolor='#dce2dc',edgecolor='#758076',lw=.35))
            else:ax.plot(a[:,0],a[:,1],color='#555555',lw=.35)

def region_axes(ax):
    land(ax);ax.set(xlim=(70,140),ylim=(15,55),xlabel='Longitude (°E)',ylabel='Latitude (°N)')
    ax.tick_params(labelsize=8)

def context():
    fig,axs=plt.subplots(1,2,figsize=(12,4.8),layout='constrained')
    for ax in axs:ax.set_facecolor('#eef5fa');land(ax,True)
    axs[0].set(xlim=(20,180),ylim=(-10,75),xlabel='Longitude (°E)',ylabel='Latitude (°N)',title='(a) Study domain in Asia')
    axs[0].add_patch(Rectangle((70,15),70,40,fill=False,edgecolor='#b22b35',lw=2))
    axs[0].text(105,11,'70–140°E, 15–55°N',ha='center',color='#99202e')
    axs[1].set(xlim=(65,145),ylim=(10,60),xlabel='Longitude (°E)',ylabel='Latitude (°N)',title='(b) ERA5 extraction window')
    axs[1].add_patch(Rectangle((70,15),70,40,fill=False,edgecolor='#b22b35',lw=2))
    for x in np.arange(70,141,5):axs[1].plot([x,x],[15,55],color='#768b9c',lw=.4,alpha=.6)
    for y in np.arange(15,56,5):axs[1].plot([70,140],[y,y],color='#768b9c',lw=.4,alpha=.6)
    axs[1].text(.5,.025,'Illustrative grid every 5°; data spacing = 0.25°',transform=axs[1].transAxes,ha='center',va='bottom',fontsize=8,bbox=dict(facecolor='white',alpha=.9,edgecolor='none',pad=3))
    fig.suptitle('ERA5 pressure-level temperature | 161 latitudes × 281 longitudes × 12 levels')
    save(fig,'fig01_region','region')
    fig,ax=plt.subplots(figsize=(13,4.4),layout='constrained');colors=['#487da7','#d5a33d','#b95f6c']
    for i,s in enumerate(P['seasons']):
        ns=[s['train_n']//24,14,14];left=0
        for j,n in enumerate(ns):
            ax.barh(3-i,n,left=left,height=.6,color=colors[j]);ax.text(left+n/2,3-i,f'{n} days',ha='center',va='center',color='white',fontsize=10);left+=n
        ax.text(left+1,3-i,f'{s["start"]} → {s["test_end"]}',va='center',fontsize=9)
    ax.set(yticks=range(4),yticklabels=[N[s] for s in S[::-1]],xlabel='Days from the start of each season',xlim=(0,131),ylim=(-.6,3.7))
    ax.legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(colors,['Development training','Validation','Test'])],loc='upper center',bbox_to_anchor=(.5,1.04),ncol=3,frameon=False)
    ax.set_title('Chronological seasonal splits | refit on training + validation before testing',pad=42)
    save(fig,'fig02_time_split','split')

def summaries():
    tt=pd.read_csv(TAB/'train_test_metrics.csv');matched=pd.read_csv(TAB/'matched_test_r2.csv')
    fig,axs=plt.subplots(1,3,figsize=(16.4,5.1),layout='constrained')
    x=np.arange(4)
    for j,a in enumerate(A):
        q=tt[(tt.task=='representation')&(tt.split=='train')&(tt.algorithm==a)].set_index('season').loc[S]
        b=axs[0].bar(x+(j-.5)*.34,q.weighted_R2,.34,label=AN[a],color=C[a]);axs[0].bar_label(b,fmt='%.3f',padding=3,fontsize=8)
    for panel,task in [(1,'representation'),(2,'24h')]:
        for j,a in enumerate(A+['persistence']):
            t='24h' if a=='persistence' else task
            q=matched[(matched.task==t)&(matched.algorithm==a)].set_index('season').loc[S]
            label=AN[a]+(' (24h reference)' if panel==1 and a=='persistence' else '')
            b=axs[panel].bar(x+(j-1)*.24,q.weighted_R2,.24,label=label,color=C[a],hatch='//' if panel==1 and a=='persistence' else None)
            axs[panel].bar_label(b,fmt='%.3f',padding=3,fontsize=7)
    titles=['(a) Training reconstruction\nAll final-training hours','(b) Test representation + forecast reference\nIdentical 52 targets; target data used by CP/EOF','(c) Test 24h forecasting\nIdentical 52 targets; all three are forecasts']
    for ax,title in zip(axs,titles):
        ax.set(xticks=x,xticklabels=[N[s] for s in S],ylim=(0,1.12),ylabel='Area-weighted anomaly R²',title=title)
        ax.legend(fontsize=8,loc='upper right');ax.grid(axis='y',alpha=.2)
    fig.suptitle('Same frozen training background | R² = 1 − weighted error energy / weighted anomaly energy',fontsize=12)
    save(fig,'fig03_weighted_r2_with_persistence','r2',source_section='21d (revised to matched test targets)')
    fig,ax=plt.subplots(figsize=(11.6,5.4),layout='constrained');width=.12
    for j,(a,part) in enumerate((a,p) for a in A+['persistence'] for p in ['train','test']):
        q=tt[(tt.task=='24h')&(tt.split==part)&(tt.algorithm==a)].set_index('season').loc[S]
        b=ax.bar(x+(j-2.5)*width,q.weighted_RMSE_K,width,label=AN[a]+(' training (fitted)' if part=='train' else ' test'),color=C[a],alpha=.55 if part=='train' else 1,hatch='//' if part=='train' else None)
        ax.bar_label(b,fmt='%.2f',padding=3,fontsize=8,rotation=90)
    ax.set(xticks=x,xticklabels=[N[s] for s in S],ylim=(0,4.25),ylabel='24h area-weighted RMSE (K)',title='24h errors: fitted training diagnostics and out-of-sample test forecasts')
    ax.legend(ncol=3,fontsize=9,loc='upper left');ax.grid(axis='y',alpha=.2)
    save(fig,'fig04_24h_train_test_rmse','rmse',source_section='21e right panel')
    daily=pd.read_csv(TAB/'daily_24h.csv');fig,axs=plt.subplots(2,2,figsize=(12,7.3),layout='constrained')
    for ax,s in zip(axs.flat,S):
        for a in A+['persistence']:
            q=daily[(daily.season==s)&(daily.algorithm==a)]
            ax.plot(pd.to_datetime(q.origin_date),q.RMSE,'o-',ms=3,color=C[a],label=AN[a])
        ax.set(title=N[s],xlabel='Forecast origin date (UTC)',ylabel='24h area-weighted RMSE (K)');ax.xaxis.set_major_locator(mdates.DayLocator(interval=3));ax.xaxis.set_major_formatter(mdates.DateFormatter('%m-%d'));ax.grid(alpha=.2);ax.legend(fontsize=9)
    fig.suptitle('Daily 24h forecasts | four origins per day; parameters frozen, observed history updated')
    save(fig,'fig05_daily_24h_rmse','daily',source_section='27')

def snapshots():
    pct=pd.read_csv(TAB/'percentage_color_scales.csv')
    for s in S:
        z=np.load(ROOT/f'plot_inputs/{s}_snapshots_200_500.npz');z={k:z[k] for k in z.files}
        def tm(t):return pd.to_datetime(int(z['start_unix'])+int(t)*3600,unit='s',utc=True).strftime('%Y-%m-%d %H UTC')
        for part in ['train',0,1,2]:
            train=part=='train';split='train' if train else 'test';day=0 if train else [1,7,13][part]
            truth=z[split+'_truth'] if train else z[split+'_truth'][part];algs=A if train else A+['persistence']
            fields={a:z[split+'_'+a] if train else z[split+'_'+a][part] for a in algs}
            role='Fitted training reconstruction' if train else f'Test origin day {day}, +24h forecast'
            when=tm(z['train_index']) if train else tm(z['test_origins'][part])+' → '+tm(z['test_targets'][part])
            stem=N[s].lower()+('_train' if train else f'_test_day{day:02d}')
            fig,axs=plt.subplots(2,1+2*len(algs),figsize=(15 if train else 18,6.2),layout='constrained')
            names=['Observed']+[AN[a] for a in algs]+[AN[a]+' error' for a in algs]
            for k,level in enumerate(PRESS):
                values=[truth[:,:,k]]+[fields[a][:,:,k] for a in algs];errors=[fields[a][:,:,k]-truth[:,:,k] for a in algs]
                lo=min(v.min() for v in values);hi=max(v.max() for v in values);lim=max(abs(v).max() for v in errors)
                if not train:
                    v=[z['test_'+a][:,:,:,k] for a in ['truth']+algs];lo=min(vv.min() for vv in v);hi=max(vv.max() for vv in v)
                    lim=max(abs(z['test_'+a][:,:,:,k]-z['test_truth'][:,:,:,k]).max() for a in algs)
                for j,(label,value) in enumerate(zip(names,values+errors)):
                    error=j>=len(values);ax=axs[k,j]
                    im=ax.pcolormesh(LON,LAT,value,cmap='RdBu_r' if error else 'viridis',vmin=-lim if error else lo,vmax=lim if error else hi,shading='auto',rasterized=True)
                    region_axes(ax);ax.set_title(label+f'\n{level} hPa',fontsize=9);ax.set_xlabel('Longitude (°E)',fontsize=8);ax.set_ylabel('Latitude (°N)',fontsize=8)
                    if j==len(values)-1:tempim=im
                fig.colorbar(tempim,ax=axs[k,:len(values)].tolist(),label='Temperature (K)',shrink=.75,pad=.02)
                fig.colorbar(im,ax=axs[k,len(values):].tolist(),label='Estimate − observed (K)',shrink=.75,pad=.02)
            fig.suptitle(f'{N[s]} | {role} | ER3 rank {int(z["rank"])}\n{when}',fontsize=12)
            save(fig,stem+'_temperature','snapshot_K',season=s,season_label=N[s],split=split,day=day,time_label=when,source_section='32b' if train else '32c')
            fig,axs=plt.subplots(2,len(algs),figsize=(10 if train else 13.5,6.8),layout='constrained')
            for k,level in enumerate(PRESS):
                lim=float(pct[(pct.season==s)&(pct.pressure_hpa==level)].iloc[0].error_max)
                for ax,a in zip(axs[k],algs):
                    err=100*(fields[a][:,:,k]-truth[:,:,k])/truth[:,:,k];assert abs(err).max()<=lim+1e-10
                    im=ax.pcolormesh(LON,LAT,err,cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-lim,vcenter=0,vmax=lim),shading='auto',rasterized=True)
                    region_axes(ax);ax.set_title(AN[a]+f' | {level} hPa')
                    w=np.cos(np.deg2rad(LAT))[:,None];mape=float(np.sum(w*abs(err))/(w.sum()*len(LON)))
                    pp=pd.read_csv(TAB/'snapshot_percentages.csv');expected=pp[(pp.season==s)&(pp.split==split)&(pp.day==day)&(pp.algorithm==a)&(pp.pressure_hpa==str(level))].iloc[0].weighted_MAPE_pct
                    np.testing.assert_allclose(mape,expected,atol=1e-11,rtol=1e-11)
                cb=fig.colorbar(im,ax=axs[k].tolist(),label='Signed relative error (%)',shrink=.8)
                cb.formatter=FuncFormatter(lambda x,pos:f'{x:+.1f}%');cb.update_ticks()
            fig.suptitle(f'{N[s]} | {role} | {when}\n100 × (estimate − observed) / observed Kelvin | red: overestimate; blue: underestimate',fontsize=11)
            save(fig,stem+'_signed_error_percent','snapshot_percent',season=s,season_label=N[s],split=split,day=day,time_label=when,source_section='32b% right half' if train else '32c% right half')
        print('SEASON_FIGURES',N[s],flush=True)

def main():
    FIG.mkdir(exist_ok=True);context();summaries();snapshots()
    (ROOT/'figure_index.json').write_text(json.dumps(INDEX,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    assert len(INDEX)==37
    print('PAPER_FIGURES_COMPLETE',len(INDEX),flush=True)

if __name__=='__main__':main()
