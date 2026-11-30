"""Fresh full-season atlas and forecast diagnostics for the complete archive."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.optimize import linear_sum_assignment
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.colors import TwoSlopeNorm
from score_updated import ROOT,read_model
SEASONS=['MAM','JJA','SON','DJF'];ALGS=['cpca_ls','eof'];AN={'cpca_ls':'cPCA+LS','eof':'EOF'};COL={'cpca_ls':'#ae4960','eof':'#217d96','persistence':'#333333','background':'#999999'}
FIG=ROOT/'figs';TAB=ROOT/'tables';V6=ROOT.parent;V4=V6.parent/'v4_realdata_ERA5'
LAT=np.arange(15,55.01,.25);LON=np.arange(70,140.01,.25);PRESS=np.array([100,125,150,175,200,225,250,300,350,400,450,500]);DIMS=(161,281,12)
W=np.broadcast_to(np.cos(np.deg2rad(LAT))[:,None,None],DIMS).reshape(-1,order='F');W/=W.sum();LAND=json.loads((V4/'data/ne_110m_land.geojson').read_text())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
R=pd.read_csv(TAB/'rank.csv');RANK={s:int(R[(R.season==s)&np.isclose(R.alpha,.05)].iloc[0]['rank']) for s in SEASONS}
REC=pd.read_csv(TAB/'reconstruction.csv');FORE=pd.read_csv(TAB/'forecast_24h.csv');COMP=[];LAYERS=[];MAIN=[];MATCH=[];CHECK=[]
def save(fig,name):
 fig.savefig(FIG/f'{name}.png',dpi=170,bbox_inches='tight');fig.savefig(FIG/f'{name}.pdf',bbox_inches='tight');plt.close(fig)
def land(ax):
 for f in LAND['features']:
  g=f['geometry'];polys=g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']]
  for p in polys:
   a=np.asarray(p[0]);ax.plot(a[:,0],a[:,1],color='#555',lw=.35)
 ax.set(xlim=(70,140),ylim=(15,55),xlabel='Longitude E',ylabel='Latitude N')
def main_atlas():
 spatial={};paths=[]
 for s in SEASONS:
  print('ATLAS',s,flush=True);folder=ROOT/f'results/{s}/fullseason';m=read_model(s,'fullseason');r=RANK[s];diag=loadmat(folder/'diagnostics.mat',simplify_cells=True);energy=diag['energy'];ranks=np.atleast_1d(diag['ranks']);ri=int(np.flatnonzero(ranks==r)[0]);tm=pd.to_datetime(m['time_unix'].ravel(),unit='s',utc=True).tz_localize(None);t=int(diag['snapshotIndex'])-1;n=len(tm);rec={};cors=[]
  log=pd.read_csv(folder/'loger.csv');rlow=int(log[(log.alpha==.05)&(log.rbar==16)].iloc[0]['rank']);paths.append(pd.read_csv(folder/'paths.csv'))
  for ai,a in enumerate(ALGS):
   C=m['cp_basis' if a=='cpca_ls' else 'eof_basis'][:,:r];F=np.linalg.solve(m['Gcp'][:r,:r],m['cp_cross'][:r]) if a=='cpca_ls' else m['eof_scores'][:r];sse=diag['sse_all'][:,ai,ri];q=REC[(REC.season==s)&(REC.algorithm==a)&(REC['rank']==r)].iloc[0]
   np.testing.assert_allclose([1-sse.sum()/energy.sum(),1-W@sse/(W@energy),np.sqrt(W@sse/n)],[q.R2,q.weighted_R2,q.weighted_RMSE_K],rtol=1e-10);assert abs(np.sum((C.T@C)*(F@F.T))/energy.sum()-q.R2)<1e-8
   MAIN.append(q.to_dict());E=energy.reshape(DIMS,order='F');S=sse.reshape(DIMS,order='F');spatial[s,a]=1-S.sum(axis=2)/E.sum(axis=2)
   for k,p in enumerate(PRESS):
    w=W.reshape(DIMS,order='F')[:,:,k];LAYERS.append(dict(season=s,algorithm=a,rank=r,pressure=p,weighted_R2=1-(w*S[:,:,k]).sum()/(w*E[:,:,k]).sum()))
   sd=F.std(axis=1,ddof=1);maps=(C*sd).reshape(DIMS+(r,),order='F');norm=np.sqrt(W@((C*sd)**2));rms=np.sqrt(np.sum(np.cos(np.deg2rad(LAT))[:,None,None,None]*maps**2,axis=(0,1))/(np.cos(np.deg2rad(LAT)).sum()*len(LON)));sel=np.argsort(-norm)[:3]
   old=C[:,:rlow];A=old*np.sqrt(W[:,None]);B=C*np.sqrt(W[:,None]);cos=(A/np.linalg.norm(A,axis=0)).T@(B/np.linalg.norm(B,axis=0));ii,jj=linear_sum_assignment(-abs(cos));cors.append((a,cos))
   for i,j in zip(ii,jj):MATCH.append(dict(season=s,algorithm=a,small_rank=rlow,ER3_rank=r,small_component=i+1,ER3_component=j+1,abs_cosine=abs(cos[i,j])))
   for j in range(r):
    k=int(np.argmax(rms[:,j]));lat,lon=np.unravel_index(np.argmax(abs(maps[:,:,k,j])),DIMS[:2]);COMP.append(dict(season=s,algorithm=a,rank=r,component=j+1,displayed=j in sel,mapRmsK=norm[j],strongestPressure=int(PRESS[k]),strongestRmsK=rms[k,j],peakLat=LAT[lat],peakLon=LON[lon],acf24=np.corrcoef(F[j,:-24],F[j,24:])[0,1],scoreSD=sd[j]))
   fig,axs=plt.subplots(3,3,figsize=(13,7.5),layout='constrained')
   for i,j in enumerate(sel):
    lim=max(abs(maps[:,:,[4,11],j]).max(),1e-12)
    for col,k in enumerate([4,11]):
     ax=axs[i,col];im=ax.pcolormesh(LON,LAT,maps[:,:,k,j],cmap='RdBu_r',vmin=-lim,vmax=lim,shading='auto',rasterized=True);land(ax);ax.set_title(f'C{j+1} | {PRESS[k]} hPa');fig.colorbar(im,ax=ax,label='K / score SD',shrink=.8)
    axs[i,2].plot(rms[:,j],PRESS,'o-',color=COL[a]);axs[i,2].invert_yaxis();axs[i,2].set(title=f'C{j+1}: vertical RMS',xlabel='Area-weighted RMS (K / score SD)',ylabel='Pressure (hPa)');axs[i,2].grid(alpha=.2)
   fig.suptitle(f'{s} | complete season | ER3 r={r} | {AN[a]} | top 3 by weighted map RMS');save(fig,f'{s}_{a}_maps')
   fig,axs=plt.subplots(3,1,figsize=(13,5.2),layout='constrained')
   for ax,j in zip(axs,sel):ax.plot(tm,F[j]/sd[j],lw=.6,color=COL[a]);ax.set_ylabel(f'C{j+1} (SD)');ax.grid(alpha=.2);ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=3,maxticks=6));ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'))
   fig.suptitle(f'{s} | ER3 r={r} | {AN[a]} | observed factor scores, not predictions');save(fig,f'{s}_{a}_time');rec[a]=(C@F[:,t]).reshape(DIMS,order='F')
  fig,axs=plt.subplots(1,2,figsize=(12,4),layout='constrained')
  for ax,(a,cos) in zip(axs,cors):
   im=ax.imshow(abs(cos),vmin=0,vmax=1,cmap='viridis',aspect='auto',extent=(.5,r+.5,rlow+.5,.5));ax.set(title=AN[a],xlabel=f'ER3 components (r={r})',ylabel=f'LogER cap16 components (r={rlow})');fig.colorbar(im,ax=ax)
  fig.suptitle(f'{s}: same-data nested basis matching; not temporal stability');save(fig,f'{s}_match')
  truth=diag['snapshot'].reshape(DIMS,order='F');panels=[('Observed anomaly',truth),('cPCA+LS',rec['cpca_ls']),('EOF',rec['eof']),('CP minus observed',rec['cpca_ls']-truth),('EOF minus observed',rec['eof']-truth)]
  fig,axs=plt.subplots(2,5,figsize=(15,6),layout='constrained')
  for row,k in enumerate([4,11]):
   lim=max(abs(v[:,:,k]).max() for _,v in panels)
   for ax,(label,v) in zip(axs[row],panels):im=ax.pcolormesh(LON,LAT,v[:,:,k],cmap='RdBu_r',vmin=-lim,vmax=lim,shading='auto',rasterized=True);land(ax);ax.set_title(f'{label}\n{PRESS[k]} hPa',fontsize=9);ax.tick_params(labelsize=7)
   fig.colorbar(im,ax=axs[row].tolist(),label='K; common scale per row',shrink=.8)
  fig.suptitle(f'{s} | ER3 r={r} | fixed middle frame {tm[t]} UTC | in-sample');save(fig,f'{s}_recon');CHECK.append(dict(season=s,models=2,status='PASS',check='SSE and projection identity'))
  del m,C,F,maps
 pd.DataFrame(MAIN).to_csv(TAB/'r2.csv',index=False);pd.DataFrame(COMP).to_csv(TAB/'components.csv',index=False);pd.DataFrame(LAYERS).to_csv(TAB/'levels.csv',index=False);pd.DataFrame(MATCH).to_csv(TAB/'matches.csv',index=False);pd.concat(paths).to_csv(TAB/'paths.csv',index=False)
 fig,axs=plt.subplots(1,2,figsize=(12,4.5),layout='constrained');x=np.arange(4);main=pd.DataFrame(MAIN)
 for ax,metric in zip(axs,['R2','weighted_R2']):
  for k,a in enumerate(ALGS):
   v=[main[(main.season==s)&(main.algorithm==a)].iloc[0][metric] for s in SEASONS];b=ax.bar(x+(k-.5)*.34,v,.34,label=AN[a],color=COL[a]);ax.bar_label(b,fmt='%.3f',padding=3)
  ax.set(xticks=x,xticklabels=[f'{s}\nr={RANK[s]}' for s in SEASONS],ylim=(0,1.15),ylabel='Anomaly R-squared',title=metric);ax.legend(ncol=2);ax.grid(axis='y',alpha=.2)
 save(fig,'r2')
 for a in ALGS:
  norm=TwoSlopeNorm(vmin=min(-1e-6,min(spatial[s,a].min() for s in SEASONS)),vcenter=0,vmax=1);fig,axs=plt.subplots(2,2,figsize=(12,7),layout='constrained')
  for ax,s in zip(axs.flat,SEASONS):im=ax.pcolormesh(LON,LAT,spatial[s,a],cmap='RdBu',norm=norm,shading='auto',rasterized=True);land(ax);ax.set_title(f'{s} r={RANK[s]}')
  fig.colorbar(im,ax=list(axs.flat),label='Local anomaly R-squared; 12 levels pooled',shrink=.8);save(fig,'spatial_'+a)
 fig,axs=plt.subplots(1,4,figsize=(13,4.6),layout='constrained',sharey=True);levels=pd.DataFrame(LAYERS)
 for ax,s in zip(axs,SEASONS):
  for a in ALGS:q=levels[(levels.season==s)&(levels.algorithm==a)];ax.plot(q.weighted_R2,q.pressure,'o-',label=AN[a],color=COL[a])
  ax.set(title=s,xlabel='Weighted anomaly R-squared',xlim=(0,1));ax.grid(alpha=.2)
 axs[0].invert_yaxis();axs[0].set_ylabel('Pressure (hPa)');axs[0].legend();save(fig,'levels')
 (ROOT/'check/atlas.json').write_text(json.dumps(dict(status='PASS',checks=CHECK,components=len(COMP)),indent=2)+'\n')
def selector_figs():
 paths=pd.read_csv(TAB/'paths.csv');fig,axs=plt.subplots(2,2,figsize=(12,6.7),layout='constrained')
 for ax,s in zip(axs.flat,SEASONS):
  q=paths[(paths.season==s)&np.isclose(paths.alpha,.05)];ax.plot(q.lag,q.rPlus,'o-',ms=3,label='Positive');ax.plot(q.lag,q.rMinus,'s--',ms=3,label='Negative');ax.axhline(RANK[s],color='#555',ls=':');ax.set(title=s,xlabel='Lag / hours',ylabel='ER3 branch count');ax.legend();ax.grid(alpha=.2)
 save(fig,'paths')
 fig,axs=plt.subplots(2,2,figsize=(12,6.7),layout='constrained');fig2,ax2=plt.subplots(2,2,figsize=(12,6.7),layout='constrained')
 for ax,bx,s in zip(axs.flat,ax2.flat,SEASONS):
  z=loadmat(ROOT/f'results/{s}/fullseason/selection.mat',simplify_cells=True);xi=R[(R.season==s)&np.isclose(R.alpha,.05)].iloc[0].xi;ct=pd.read_csv(TAB/'loger.csv');ct=ct[(ct.season==s)&(ct.alpha==.05)&(ct.rbar>16)].iloc[0].cT
  for key,label,color in [('upper','Positive','#217d96'),('lower','Negative','#ae4960')]:
   v=z['sp'][key][23];rat=v[1:]/v[:-1];tr=np.array([min(rat[k:k+3]) for k in range(80)]);ax.plot(range(80),tr,label=label,color=color)
   L=np.log(np.maximum(1,v/2));lr=(L[1:]+ct)/(L[:-1]+ct);bx.plot(np.arange(1,len(lr)+1),lr,label=label,color=color,lw=.8);winner=np.argmin(lr);bx.plot(winner+1,lr[winner],'o',color=color);bx.annotate(str(winner+1),(winner+1,lr[winner]),xytext=(5,8),textcoords='offset points')
  ax.axhline(xi,color='k',ls='--');ax.set(title=s,xlabel='Candidate k (plot zoom)',ylabel='Minimum of next three ratios',ylim=(.65,1.01));ax.legend(fontsize=8)
  bx.set(title=s,xlabel='LogER candidate k (full spectrum)',ylabel='(L[k+1]+c) / (L[k]+c)');bx.legend(fontsize=8)
 save(fig,'plateau');save(fig2,'loger_ratios')
def forecast_figs():
 fig,axs=plt.subplots(2,2,figsize=(12,7),layout='constrained')
 for ax,s in zip(axs.flat,SEASONS):
  for a in ALGS:
   q=FORE[(FORE.season==s)&(FORE.algorithm==a)];vals=[q[q.selector==sel].iloc[0].weighted_RMSE_K for sel in ['r8','r16','r24','ER3']];ax.plot(range(4),vals,'o-',label=AN[a],color=COL[a])
  base=FORE[(FORE.season==s)&(FORE.algorithm=='persistence')].iloc[0].weighted_RMSE_K;ax.axhline(base,color='#333',ls='--',label='persistence');ax.set(title=s,xticks=range(4),xticklabels=['r=8','r=16','r=24','ER3'],ylabel='24h weighted RMSE / K');ax.legend(fontsize=8);ax.grid(alpha=.2)
 save(fig,'forecast_rank')
 rep=pd.read_csv(TAB/'representation_metrics.csv');fig,axs=plt.subplots(1,2,figsize=(12,4.6),layout='constrained')
 for ax,a in zip(axs,ALGS):
  for s,col in zip(SEASONS,plt.cm.tab10.colors):
   q=rep[(rep.season==s)&(rep.algorithm==a)];ax.plot(range(4),[q[q.selector==sel].iloc[0].weighted_R2 for sel in ['r8','r16','r24','ER3']],'o-',label=s,color=col)
  ax.set(title=AN[a],xticks=range(4),xticklabels=['r=8','r=16','r=24','ER3'],ylabel='Held-out representation weighted R-squared');ax.legend();ax.grid(alpha=.2)
 save(fig,'heldout_representation')
 daily=pd.read_csv(TAB/'daily_24h.csv')
 for metric in ['RMSE','skill']:
  fig,axs=plt.subplots(2,2,figsize=(12,7),layout='constrained')
  for ax,s in zip(axs.flat,SEASONS):
   for a in ALGS+(['persistence'] if metric=='RMSE' else []):
    q=daily[(daily.season==s)&(daily.algorithm==a)];ax.plot(pd.to_datetime(q.origin_date),q[metric],'o-',ms=3,label=AN.get(a,a),color=COL[a])
   if metric=='skill':ax.axhline(0,color='k',ls='--')
   ax.set(title=f'{s}: every forecast is 24h ahead',xlabel='Forecast origin date (UTC)',ylabel='Weighted RMSE / K' if metric=='RMSE' else 'Skill vs same-day persistence');ax.xaxis.set_major_locator(mdates.DayLocator(interval=3));ax.xaxis.set_major_formatter(mdates.DateFormatter('%m-%d'));ax.legend(fontsize=8);ax.grid(alpha=.2)
  save(fig,'daily_'+metric)
 de=pd.read_csv(TAB/'forecast_decomposition.csv');fig,axs=plt.subplots(2,4,figsize=(15,6),layout='constrained')
 for row,a in enumerate(ALGS):
  for ax,s in zip(axs[row],SEASONS):
   q=de[(de.season==s)&(de.algorithm==a)].groupby('day').mean(numeric_only=True)
   for key,label,col in [('representation_MSE','Representation','#46769c'),('factor_MSE','Factor dynamics','#c17e38'),('weighted_cross_term','Cross term','#8a729c'),('total_MSE','Total','#222')]:ax.plot(q.index,q[key],label=label,color=col,lw=1.3)
   ax.set(title=s+' '+AN[a],xlabel='Origin day (fixed +24h)',ylabel='Weighted MSE / K2');ax.grid(alpha=.2)
 axs[0,0].legend(fontsize=7);save(fig,'forecast_decomposition')
 win=pd.read_csv(TAB/'window_24h.csv');fig,axs=plt.subplots(2,2,figsize=(12,7),layout='constrained')
 for ax,s in zip(axs.flat,SEASONS):
  for a in ALGS:q=win[(win.season==s)&(win.algorithm==a)].sort_values('final_days');ax.plot(q.final_days,q.weighted_RMSE_K,'o-',label=AN[a],color=COL[a])
  ax.axhline(FORE[(FORE.season==s)&(FORE.algorithm=='persistence')].iloc[0].weighted_RMSE_K,color='#333',ls='--',label='persistence');ax.set(title=s,xlabel='Final training + validation days',ylabel='24h weighted RMSE / K');ax.legend(fontsize=8);ax.grid(alpha=.2)
 save(fig,'windows')
 lev=pd.read_csv(TAB/'by_level.csv');fig,axs=plt.subplots(1,4,figsize=(13,4.7),layout='constrained',sharey=True)
 for ax,s in zip(axs,SEASONS):
  for a in ALGS+['persistence']:
   q=lev[(lev.season==s)&(lev.algorithm==a)&(lev.horizon==24)&lev.selector.isin(['ER3','baseline'])];ax.plot(q.weighted_RMSE_K,q.pressure_hpa,'o-',label=AN.get(a,a),color=COL[a])
  ax.set(title=s,xlabel='24h RMSE / K');ax.grid(alpha=.2)
 axs[0].invert_yaxis();axs[0].legend(fontsize=8);axs[0].set_ylabel('Pressure / hPa');save(fig,'forecast_levels')
 for a in ALGS:
  maps={}
  for s in SEASONS:
   z=np.load(ROOT/f'results/{s}/spatial_errors.npz');maps[s]=1-z[a+'__ER3__h24_sse']/z['persistence__h24_sse']
  norm=TwoSlopeNorm(vmin=min(-.01,min(v.min() for v in maps.values())),vcenter=0,vmax=max(.01,max(v.max() for v in maps.values())));fig,axs=plt.subplots(2,2,figsize=(12,7),layout='constrained')
  for ax,s in zip(axs.flat,SEASONS):im=ax.pcolormesh(LON,LAT,maps[s],cmap='RdBu',norm=norm,shading='auto',rasterized=True);land(ax);ax.set_title(s)
  fig.colorbar(im,ax=list(axs.flat),label='Local 24h skill vs persistence; 12 levels pooled',shrink=.8);fig.suptitle(AN[a]+' ER3 | all values retained');save(fig,'forecast_spatial_'+a)
 temporal=pd.read_csv(TAB/'temporal_representation.csv');stab=pd.read_csv(TAB/'temporal_stability.csv');fig,axs=plt.subplots(1,2,figsize=(12,4.5),layout='constrained')
 for ax,metric in zip(axs,['matched_abs_cosine','mean_principal_cos2']):
  for i,a in enumerate(ALGS):q=stab[stab.algorithm==a].set_index('season').loc[SEASONS];ax.bar(np.arange(4)+(i-.5)*.34,q[metric],.34,label=AN[a],color=COL[a])
  ax.set(xticks=range(4),xticklabels=SEASONS,ylim=(0,1),title=metric);ax.legend()
 save(fig,'temporal_stability')
 fig,axs=plt.subplots(1,2,figsize=(12,4.5),layout='constrained')
 for ax,a in zip(axs,ALGS):
  for bg,col in [('frozen_background','#217d96'),('target_local_background','#ae4960')]:
   q=temporal[(temporal.train_phase=='early')&(temporal.algorithm==a)&(temporal.background==bg)].set_index('season').loc[SEASONS];ax.plot(range(4),q.weighted_R2,'o-',label=bg.replace('_',' '),color=col)
  ax.axhline(0,color='k',ls=':');ax.set(xticks=range(4),xticklabels=SEASONS,title=AN[a]+' r17: early 28d -> late 28d',ylabel='Representation weighted R-squared');ax.legend(fontsize=8)
 save(fig,'temporal_transfer')
 fig,axs=plt.subplots(1,2,figsize=(12,4.5),layout='constrained')
 for ax,a in zip(axs,ALGS):
  q=temporal[(temporal.train_phase=='MAM2025_fullseason')&(temporal.algorithm==a)];labels=[];vals=[]
  for month in ['2026-03','2026-04']:
   for bg in ['frozen_background','target_local_background']:
    rr=q[(q.target==month)&(q.background==bg)&(q['rank']==RANK['MAM'])].iloc[0];labels.append(month+'\n'+('frozen BG' if bg=='frozen_background' else 'local BG'));vals.append(rr.weighted_R2)
  ax.bar(range(4),vals,color=['#217d96','#ae4960']*2);ax.set(xticks=range(4),xticklabels=labels,title=AN[a]+' ER3 MAM2025 -> 2026',ylabel='Representation weighted R-squared');ax.axhline(0,color='k')
 save(fig,'calendar_transfer')
def main():main_atlas();selector_figs();forecast_figs();print('ASSETS_COMPLETE',len(list(FIG.glob('*.png'))),flush=True)
if __name__=='__main__':main()
