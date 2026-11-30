"""ER3 East Asia review: verified existing fits, fresh figures, no refitting."""
import os
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4'
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
import h5py
from scipy.io import loadmat
from scipy.optimize import linear_sum_assignment
from netCDF4 import Dataset,num2date
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.colors import TwoSlopeNorm

ROOT=Path(__file__).resolve().parents[1];V6=ROOT.parent;P=V6.parent;V4=P/'v4_realdata_ERA5';V5=P/'v5_realdata_ERA5'
FIG=ROOT/'figs';TAB=ROOT/'tables';CHK=ROOT/'check'
SEASONS=['MAM','JJA','SON','DJF'];RANK={'MAM':37,'JJA':38,'SON':41,'DJF':38}
LAT=np.arange(15,55.01,.25);LON=np.arange(70,140.01,.25);PRESS=np.array([100,125,150,175,200,225,250,300,350,400,450,500]);DIMS=(161,281,12)
W=np.broadcast_to(np.cos(np.deg2rad(LAT))[:,None,None],DIMS).reshape(-1,order='F');W=W/W.sum()
LAND=json.loads((V4/'data/ne_110m_land.geojson').read_text())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
sources=set();checks=[];components=[];matches=[];scenes=[];seasontimes=[];energies={};spatial={};rankpaths=[];rankrows=[]
def use(path):sources.add(Path(path));return Path(path)
def mat(path):return loadmat(use(path),simplify_cells=True)
def save(fig,name):
 fig.savefig(FIG/(name+'.png'),dpi=160,bbox_inches='tight');fig.savefig(FIG/(name+'.pdf'),bbox_inches='tight');plt.close(fig)
def land(ax):
 for f in LAND['features']:
  g=f['geometry'];polys=g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']]
  for poly in polys:
   a=np.asarray(poly[0]);ax.plot(a[:,0],a[:,1],color='#555',lw=.35)
 ax.set(xlim=(70,140),ylim=(15,55),xlabel='Longitude E',ylabel='Latitude N')
def model(season,r,alg):
 m=mat(V6/f'results/{season}/r{r:03d}/{alg}.mat')['m'];F=m['scores']
 if alg=='cpca_ls':C=np.einsum('ir,jr,kr->ijkr',*m['A']).reshape((-1,r),order='F')
 else:
  with h5py.File(use(V6/f'results/{season}/eof_basis.mat')) as h:C=h['V'][:r,:].T
 return C,F,m

def rank_audit():
 sensitivity=pd.read_csv(use(V6/'tables/rank_sensitivity.csv'))
 for s in SEASONS:
  sp=mat(V6/f'loger_full_search/{s}/full_spectra.mat')['sp']
  cal=pd.read_csv(use(V6/f'calibration/T{sp["T"]}/thresholds.csv'))
  eta=mat(V6/f'calibration/T{sp["T"]}/pool.mat')['eta'];se=np.sort(eta)
  for alpha in [.05,.005,.001]:
   q=cal[(cal.m==99999)&np.isclose(cal.alpha,alpha)].iloc[0];xi=float(q.xi)
   assert abs(xi-se[int(np.ceil(99999*alpha))-1])<1e-14
   paths=[]
   for h in range(24):
    counts=[];limits=[];entry=[]
    for e in ['upper','lowerMagnitude']:
     x=sp[e][h];x=x[x>0];theta=x[1:]/x[:-1]
     hit=np.flatnonzero(np.convolve((theta>xi).astype(int),np.ones(3,dtype=int),'valid')==3)
     assert len(hit)>0;k=int(hit[0]);counts.append(k);limits.append(len(x)-4);entry.append(float(x[k]))
    rp,rm=counts;chi=np.inf if rp!=rm else (0 if rp==0 else float(np.max(abs(sp['upper'][h,:rp]-sp['lowerMagnitude'][h,:rm]))))
    paths.append(dict(season=s,alpha=alpha,lag=h+1,rPlus=rp,rMinus=rm,chi=chi,accepted=chi<=.1,capPlus=limits[0],capMinus=limits[1],plateauStartPlus=entry[0],plateauStartMinus=entry[1]))
   hits=[p for p in paths if p['accepted']];stop=hits[0] if hits else paths[-1];r=max(stop['rPlus'],stop['rMinus']);us=[p['rPlus']+p['rMinus'] for p in paths];ls=[max(p['rPlus'],p['rMinus']) for p in paths]
   old=sensitivity[(sensitivity.season==s)&(sensitivity.method=='er3')&(sensitivity.rbar==128)&(sensitivity.m==99999)&np.isclose(sensitivity.alpha,alpha)].iloc[0]
   assert r==int(old['rank'])==RANK[s] and stop['lag']==old.stop_lag and not hits
   rankrows.append(dict(season=s,T=int(sp['T']),alpha=alpha,xi=xi,rank=r,positive=stop['rPlus'],negative=stop['rMinus'],stopLag=stop['lag'],status='terminal',Lstar=max(max(ls),max(us)-min(us)),Ustar=max(us),confirmedAllBranches=True))
   rankpaths.extend(paths)
 pd.DataFrame(rankrows).to_csv(TAB/'rank.csv',index=False);pd.DataFrame(rankpaths).to_csv(TAB/'paths.csv',index=False)
 checks.append(dict(check='Full positive spectrum ER3 replay, three alphas',lag_paths=288,branches=576,passed=True))

def inventory():
 index=pd.read_csv(use(V4/'data/available_time_index.csv'));time=pd.to_datetime(index.time,utc=True)
 assert len(index)==9480 and time.is_unique and (time.diff().dropna()==pd.Timedelta(hours=1)).all()
 files=[]
 for file,g in index.groupby('file'):
  p=Path(file);assert p.exists()
  with Dataset(p) as ds:
   hours=ds['time'][:];actual=pd.to_datetime(np.asarray(hours),unit='h',origin='unix',utc=True)
   assert np.array_equal(actual.asi8,pd.to_datetime(g.time,utc=True).array.asi8)
   assert tuple(ds['temperature'].shape)==DIMS+(len(g),)
   assert np.array_equal(ds['latitude'][:],LAT) and np.array_equal(ds['longitude'][:],LON) and np.array_equal(ds['pressure'][:],PRESS)
   assert str(ds.expver)=='1'
   files.append(dict(file=p.name,start=str(actual[0]),end=str(actual[-1]),hours=len(g),bytes=p.stat().st_size,expver=ds.expver,source_sha256=ds.source_sha256))
 pd.DataFrame(files).to_csv(TAB/'data_inventory.csv',index=False)
 monthly=index.assign(month=time.dt.strftime('%Y-%m')).groupby('month').size().reset_index(name='hours')
 monthly['role']=np.where(monthly.month=='2026-04','already used by v5 rank17 representation validation','used in seasonal fitting and method comparison')
 monthly.to_csv(TAB/'months.csv',index=False)
 details=dict(start=str(time.iloc[0]),end=str(time.iloc[-1]),hours=len(index),files=len(files),bytes=sum(f['bytes'] for f in files),missingHours=0,expver='1',aprilPreviouslyUsed=True)
 (CHK/'inventory.json').write_text(json.dumps(details,indent=2)+'\n')
 return details

def seasonal_assets():
 metrics=pd.read_csv(use(V6/'tables/reconstruction_metrics.csv'));main=[];layers=[]
 for s in SEASONS:
  r=RANK[s];print('SEASON',s,'rank',r,flush=True)
  bg=mat(V4/f'results/{s}/background_plot_data.mat')['background'];time=pd.to_datetime(bg['time_unix'],unit='s',utc=True).tz_localize(None);n=len(time);t=n//2
  segments=np.split(np.arange(n),np.flatnonzero(np.diff(bg['time_unix'])>3601)+1)
  seasontimes.append(dict(season=s,n=n,T=int(next(x['T'] for x in rankrows if x['season']==s)),segments=[dict(start=str(time[z[0]]),end=str(time[z[-1]]),hours=len(z)) for z in segments],snapshot=str(time[t]),snapshotIndex=t+1))
  with h5py.File(use(V4/f'results/{s}/prepared.mat')) as f:
   centered=f['bg/centered_energy'][:].ravel();starts=f['D/starts'][:].ravel().astype(int)-1;counts=f['D/counts'][:].ravel().astype(int)
  recons={};correlations=[]
  rlow=int(pd.read_csv(V6/'tables/rank_comparison.csv').set_index('season').loc[s,'Log_ER'])
  for alg in ['cpca_ls','eof']:
   C,F,m=model(s,r,alg);diag=mat(V6/f'results/{s}/r{r:03d}/{alg}_diagnostics.mat');sse=diag['sse'];energy=diag['energy'];energies[s]=energy
   q=metrics[(metrics.season==s)&(metrics['rank']==r)&(metrics.algorithm==alg)].iloc[0]
   values={'R2':1-sse.sum()/energy.sum(),'weighted_R2':1-W@sse/(W@energy),'weighted_RMSE_K':np.sqrt(W@sse/n),'weighted_R2_with_background':1-W@sse/(W@centered)}
   err=max(abs(values[k]-q[k]) for k in values);assert err<1e-10
   explained=float(np.sum((C.T@C)*(F@F.T)));assert abs(explained/energy.sum()-q.R2)<1e-8
   checks.append(dict(season=s,algorithm=alg,check='SSE and projection energy reproduce saved metrics',metricMaxError=err,projectionError=abs(explained/energy.sum()-q.R2)))
   row=q.to_dict();row['selector']='ER3 full positive spectrum';row['n']=n;row['backgroundWeightedR2']=1-W@energy/(W@centered);row['backgroundR2']=1-energy.sum()/centered.sum();main.append(row)
   E=energy.reshape(DIMS,order='F');S=sse.reshape(DIMS,order='F');spatial[(s,alg)]=1-S.sum(axis=2)/E.sum(axis=2)
   for k,p in enumerate(PRESS):
    w=W.reshape(DIMS,order='F')[:,:,k];layers.append(dict(season=s,algorithm=alg,rank=r,pressure=int(p),weighted_R2=1-np.sum(w*S[:,:,k])/np.sum(w*E[:,:,k])))
   sd=F.std(axis=1,ddof=1);M=C*sd;maps=M.reshape(DIMS+(r,),order='F');rms=np.sqrt(np.sum(np.cos(np.deg2rad(LAT))[:,None,None,None]*maps**2,axis=(0,1))/(np.cos(np.deg2rad(LAT)).sum()*len(LON)))
   norms=np.sqrt(W@(M*M));sel=np.argsort(-norms)[:3]
   old,_,_=model(s,rlow,alg);AA=old*np.sqrt(W)[:,None];BB=C*np.sqrt(W)[:,None];cos=(AA/np.linalg.norm(AA,axis=0)).T@(BB/np.linalg.norm(BB,axis=0));ii,jj=linear_sum_assignment(-abs(cos));correlations.append((alg,cos))
   for i,j in zip(ii,jj):matches.append(dict(season=s,algorithm=alg,oldRank=rlow,newRank=r,oldComponent=i+1,newComponent=j+1,signedCosine=cos[i,j],absoluteCosine=abs(cos[i,j])))
   for j in range(r):
    k=int(np.argmax(rms[:,j]));a,b=np.unravel_index(np.argmax(abs(maps[:,:,k,j])),DIMS[:2]);x=np.concatenate([F[j,z[:-24]] for z in segments]);y=np.concatenate([F[j,z[24:]] for z in segments])
    components.append(dict(season=s,algorithm=alg,rank=r,component=j+1,displayed=j in sel,mapRmsK=norms[j],strongestPressure=int(PRESS[k]),strongestRmsK=rms[k,j],peakLat=LAT[a],peakLon=LON[b],acf24=float(np.corrcoef(x,y)[0,1]),corr200500=float(np.corrcoef(maps[:,:,4,j].ravel(),maps[:,:,11,j].ravel())[0,1]),scoreSD=sd[j]))
   fig,axs=plt.subplots(3,3,figsize=(13,7.7),layout='constrained')
   for i,j in enumerate(sel):
    lim=max(abs(maps[:,:,[4,11],j]).max(),1e-12)
    for col,k in enumerate([4,11]):
     ax=axs[i,col];im=ax.pcolormesh(LON,LAT,maps[:,:,k,j],cmap='RdBu_r',vmin=-lim,vmax=lim,shading='auto',rasterized=True);land(ax);ax.set_title(f'C{j+1} | {PRESS[k]} hPa');fig.colorbar(im,ax=ax,label='K / score SD',shrink=.75)
    axs[i,2].plot(rms[:,j],PRESS,'o-',color='#277b92');axs[i,2].invert_yaxis();axs[i,2].grid(alpha=.2);axs[i,2].set(title=f'C{j+1} | vertical RMS',xlabel='Area-weighted RMS (K / score SD)',ylabel='Pressure (hPa)')
   fig.suptitle(f'{s} | ER3 r={r} | {alg} | top 3 by weighted map RMS\nOne color scale per component across 200/500 hPa; original component IDs')
   save(fig,f'{s}_{alg}_maps')
   fig,axs=plt.subplots(3,len(segments),figsize=(13,5.7),layout='constrained',squeeze=False,sharey='row',gridspec_kw={'width_ratios':[len(z) for z in segments]})
   for i,j in enumerate(sel):
    for ax,z in zip(axs[i],segments):
     ax.plot(time[z],F[j,z]/sd[j],lw=.65,color='#277b92');ax.set_ylabel(f'C{j+1} (SD)');ax.grid(alpha=.2);ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=3,maxticks=5));ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'));ax.tick_params(axis='x',labelsize=8)
   fig.suptitle(f'{s} | ER3 r={r} | {alg} | matching factor time courses\nActual UTC; no line across missing months')
   save(fig,f'{s}_{alg}_time');recons[alg]=(C@F[:,t]).reshape(DIMS,order='F')
   del C,F,M,maps,old,AA,BB
  fig,axs=plt.subplots(1,2,figsize=(12,4.4),layout='constrained')
  for ax,(alg,cos) in zip(axs,correlations):
   im=ax.imshow(abs(cos),vmin=0,vmax=1,aspect='auto',cmap='viridis',extent=(.5,r+.5,rlow+.5,.5));ax.set(title=alg,xlabel=f'ER3 component (r={r})',ylabel=f'Historical component (r={rlow})');fig.colorbar(im,ax=ax,label='Absolute area-weighted cosine')
  fig.suptitle(f'{s}: same data, nested dictionaries; not independent stability evidence');save(fig,f'{s}_match')
  y=np.empty(np.prod(DIMS))
  for b,(start,count) in enumerate(zip(starts,counts),1):
   path=V4/f'results/{s}/residual_blocks/block_{b:05d}.bin';assert path.stat().st_size==count*n*8
   block=np.memmap(path,dtype='<f8',mode='r',shape=(count,n),order='F');y[start:start+count]=block[:,t];del block
  error=float(np.max(abs(y[np.asarray(bg['sample_rows'],int)-1]-bg['sample_residual'][:,t])));assert error<1e-8
  checks.append(dict(season=s,check='Snapshot matches cached observed anomaly sample rows',error=error))
  truth=y.reshape(DIMS,order='F');panels=[('Observed anomaly',truth),('cPCA+LS',recons['cpca_ls']),('EOF',recons['eof']),('CP minus observed',recons['cpca_ls']-truth),('EOF minus observed',recons['eof']-truth)]
  fig,axs=plt.subplots(2,5,figsize=(15,6.3),layout='constrained')
  for row,k in enumerate([4,11]):
   lim=max(abs(v[:,:,k]).max() for _,v in panels)
   for ax,(label,v) in zip(axs[row],panels):
    im=ax.pcolormesh(LON,LAT,v[:,:,k],cmap='RdBu_r',vmin=-lim,vmax=lim,shading='auto',rasterized=True);land(ax);ax.set_title(f'{label}\n{PRESS[k]} hPa',fontsize=9);ax.tick_params(labelsize=7)
   fig.colorbar(im,ax=axs[row].tolist(),label='K; common scale within each row',shrink=.8)
  fig.suptitle(f'{s} | ER3 r={r} | fixed middle frame: {time[t]} UTC | in-sample anomaly reconstruction');save(fig,f'{s}_recon')
 pd.DataFrame(main).to_csv(TAB/'r2.csv',index=False);pd.DataFrame(layers).to_csv(TAB/'levels.csv',index=False);pd.DataFrame(components).to_csv(TAB/'components.csv',index=False);pd.DataFrame(matches).to_csv(TAB/'matches.csv',index=False)
 (CHK/'seasons.json').write_text(json.dumps(seasontimes,indent=2)+'\n')
 return pd.DataFrame(main),pd.DataFrame(layers)

def overview(main,levels):
 fig,axs=plt.subplots(1,2,figsize=(12,4.6),layout='constrained');x=np.arange(4)
 for ax,metric,title in zip(axs,['R2','weighted_R2'],['Unweighted anomaly R-squared','Area-weighted anomaly R-squared']):
  for k,(alg,label,col) in enumerate([('cpca_ls','cPCA + joint LS','#307e9a'),('eof','EOF','#de8849')]):
   v=[main[(main.season==s)&(main.algorithm==alg)].iloc[0][metric] for s in SEASONS];b=ax.bar(x+(k-.5)*.32,v,.32,label=label,color=col);ax.bar_label(b,fmt='%.3f',padding=3,fontsize=9)
  ax.set(xticks=x,xticklabels=[f'{s}\nr={RANK[s]}' for s in SEASONS],ylim=(0,1.18),ylabel='R-squared',title=title);ax.legend(loc='upper center',fontsize=9,ncol=2);ax.grid(axis='y',alpha=.15)
 save(fig,'r2')
 paths=pd.DataFrame(rankpaths);fig,axs=plt.subplots(2,2,figsize=(12,7),layout='constrained')
 for ax,s in zip(axs.flat,SEASONS):
  a=paths[(paths.season==s)&np.isclose(paths.alpha,.05)];ax.plot(a.lag,a.rPlus,'o-',ms=3,label='Positive edge');ax.plot(a.lag,a.rMinus,'s--',ms=3,label='Negative edge');ax.axvline(24,color='gray',ls=':');ax.axhline(RANK[s],color='#922c57',ls=':',label=f'Terminal rank {RANK[s]}');ax.set(title=s,xlabel='Lag (hours)',ylabel='ER3 branch count',xticks=[1,6,12,18,24]);ax.grid(alpha=.2);ax.legend(fontsize=8)
 fig.suptitle('ER3, alpha=.05: all positive eigenvalues available; all four seasons terminal');save(fig,'paths')
 fig,axs=plt.subplots(2,2,figsize=(12,7),layout='constrained')
 for ax,s in zip(axs.flat,SEASONS):
  sp=mat(V6/f'loger_full_search/{s}/full_spectra.mat')['sp'];xi=next(q['xi'] for q in rankrows if q['season']==s and q['alpha']==.05)
  for e,label,col in [('upper','Positive','#307e9a'),('lowerMagnitude','Negative','#de8849')]:
   xx=sp[e][23];theta=xx[1:]/xx[:-1];k=np.arange(80);plateau=np.array([min(theta[j:j+3]) for j in k]);hit=np.flatnonzero(plateau>xi)[0];ax.plot(k,plateau,label=label,color=col);ax.plot(hit,plateau[hit],'o',color=col);ax.annotate(str(hit),(hit,plateau[hit]),xytext=(4,-15 if e=='upper' else 10),textcoords='offset points',color=col)
  ax.axhline(xi,color='black',ls='--',label=f'xi={xi:.6f}');ax.set(title=s,xlabel='Candidate rank k',ylabel='Minimum of next 3 ratios',ylim=(.65,1.008));ax.legend(fontsize=8)
 fig.suptitle('ER3 stopping condition at lag 24 (visual zoom; full spectrum used)');save(fig,'plateau')
 fig,axs=plt.subplots(1,4,figsize=(13,4.5),sharey=True,layout='constrained')
 for ax,s in zip(axs,SEASONS):
  for alg,label,col in [('cpca_ls','cPCA+LS','#307e9a'),('eof','EOF','#de8849')]:
   a=levels[(levels.season==s)&(levels.algorithm==alg)];ax.plot(a.weighted_R2,a.pressure,'o-',label=label,color=col)
  ax.set(title=f'{s}, r={RANK[s]}',xlabel='Area-weighted R-squared',xlim=(0,1));ax.grid(alpha=.2)
 axs[0].invert_yaxis();axs[0].set_ylabel('Pressure (hPa)');axs[0].legend(fontsize=8);save(fig,'levels')
 for alg in ['cpca_ls','eof']:
  low=min(float(np.nanmin(spatial[(s,alg)])) for s in SEASONS);norm=TwoSlopeNorm(vmin=min(low,-1e-6),vcenter=0,vmax=1)
  fig,axs=plt.subplots(2,2,figsize=(12,7),layout='constrained')
  for ax,s in zip(axs.flat,SEASONS):
   im=ax.pcolormesh(LON,LAT,spatial[(s,alg)],cmap='RdBu',norm=norm,shading='auto',rasterized=True);land(ax);ax.set_title(f'{s}, r={RANK[s]}')
  fig.colorbar(im,ax=axs.ravel().tolist(),label='Local anomaly R-squared; 12 levels pooled',shrink=.85);fig.suptitle(f'ER3 | {alg} | same color scale across seasons; negative scores retained');save(fig,'spatial_'+alg)

def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for b in iter(lambda:f.read(4<<20),b''):h.update(b)
 return h.hexdigest()

def main():
 rank_audit();inventory();a,b=seasonal_assets();overview(a,b)
 sources.update([P/'REALDATA_EXPERIMENTS_MASTER_REVIEW_ZH.md',P/'REALDATA_JUDGEMENT_AND_PAPER_ADVICE_ZH.md',V5/'Interpretation_val/tables/representation_metrics.csv',V5/'Interpretation_val/protocol.json'])
 manifest=[dict(path=str(p.relative_to(P)),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(sources)]
 (CHK/'sources.json').write_text(json.dumps(manifest,indent=2)+'\n');(CHK/'checks.json').write_text(json.dumps(dict(status='PASS',checks=checks,mainRows=len(a),components=len(components),newFigures=len(list(FIG.glob('*.png'))),scope='Postprocess existing ER3 fits; no new fitting, forecasting, or download'),indent=2)+'\n')
 print('ASSETS_COMPLETE',len(a),'models',len(components),'components',flush=True)
if __name__=='__main__':main()
