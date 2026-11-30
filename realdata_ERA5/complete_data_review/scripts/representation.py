"""Updated temporal representation/stability and frozen MAM2025 transfer."""
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from netCDF4 import Dataset
from score_updated import ROOT,P,read_model
SEASONS=['MAM','JJA','SON','DJF'];ALGS=['cpca_ls','eof'];V4=ROOT.parent.parent/'v4_realdata_ERA5'
def design_at(seconds,m):
 seconds=np.asarray(seconds);u=((seconds-m['reference_origin'])/3600-m['reference_center'])/m['reference_scale'];hour=(seconds//3600)%24
 return np.column_stack([np.ones(len(seconds)),u,np.cos(2*np.pi*hour/24),np.sin(2*np.pi*hour/24),np.cos(4*np.pi*hour/24),np.sin(4*np.pi*hour/24)])
def score_field(raw,time,m,r):
 n,d=raw.shape;des=design_at(time,m);local=des.copy();local[:,1]=np.linspace(-1,1,n);Q,_=np.linalg.qr(local);w=np.tile(np.cos(np.deg2rad(np.arange(15,55.01,.25))),281*12);w/=w.sum()
 out={};cross={};wc={};gram={};wg={};en={};uc={};models={a:m['cp_basis' if a=='cpca_ls' else 'eof_basis'][:,:r] for a in ALGS};sample_ix=np.array([0,n//2,n-1]);sample_residuals={}
 for variant in ['frozen_background','target_local_background']:
  en[variant]=np.zeros(n);uc[variant]=np.zeros(n);sample_residuals[variant]=np.empty((3,d))
  for a in ALGS:cross[variant,a]=np.zeros((n,r));wc[variant,a]=np.zeros((n,r))
 for a,V in models.items():gram[a]=V.T@V;wg[a]=V.T@(w[:,None]*V)
 for lo in range(0,d,8192):
  sl=slice(lo,min(d,lo+8192));x=np.asarray(raw[:,sl],float);variants={'frozen_background':x-des@m['background'][sl].T,'target_local_background':x-Q@(Q.T@x)}
  for variant,y in variants.items():
   en[variant]+=(y*y)@w[sl];uc[variant]+=(y*y).sum(axis=1);sample_residuals[variant][:,sl]=y[sample_ix]
   for a,V in models.items():cross[variant,a]+=y@V[sl];wc[variant,a]+=(y*w[sl])@V[sl]
 for variant in en:
  for a in ALGS:
   F=np.linalg.solve(gram[a],cross[variant,a].T).T;sse=en[variant]-2*(F*wc[variant,a]).sum(axis=1)+np.einsum('ti,ij,tj->t',F,wg[a],F);use=uc[variant]-2*(F*cross[variant,a]).sum(axis=1)+np.einsum('ti,ij,tj->t',F,gram[a],F)
   assert sse.min()>-1e-8
   direct=((sample_residuals[variant]-F[sample_ix]@models[a].T)**2)@w
   np.testing.assert_allclose(direct,sse[sample_ix],rtol=1e-8,atol=1e-8)
   out[variant,a]=dict(weighted_R2=1-sse.sum()/en[variant].sum(),R2=1-use.sum()/uc[variant].sum(),weighted_RMSE_K=np.sqrt(sse.mean()),sse=sse,energy=en[variant])
 return out
def main():
 rows=[];match=[];rng=np.random.default_rng(20261103);checks=[]
 def add_scores(out,meta):
  for (variant,a),q in out.items():
   n=len(q['sse']);block=72;inds=((rng.integers(n,size=(1000,int(np.ceil(n/block)),1))+np.arange(block))%n).reshape(1000,-1)[:,:n];v=1-q['sse'][inds].sum(axis=1)/q['energy'][inds].sum(axis=1);lo,hi=np.quantile(v,[.025,.975]);rows.append({**meta,'algorithm':a,'background':variant,'weighted_R2':q['weighted_R2'],'R2':q['R2'],'weighted_RMSE_K':q['weighted_RMSE_K'],'R2_lo':lo,'R2_hi':hi,'hours':n})
 for s in SEASONS:
  meta=json.loads((ROOT/f'cache/{s}/metadata.json').read_text());raw=np.memmap(meta['binary_path'],dtype='<f4',mode='r',shape=(meta['n'],meta['d']));models={}
  for phase in ['early','late']:
   m=read_model(s,phase);models[phase]=m;other='late' if phase=='early' else 'early';offset=meta['n']-672 if other=='late' else 0;tm=meta['start_unix']+(offset+np.arange(672))*3600
   print('REPRESENT',s,phase,'to',other,flush=True);add_scores(score_field(raw[offset:offset+672],tm,m,17),dict(season=s,train_phase=phase,target=other,rank=17,role='causal representation transfer' if phase=='early' else 'reverse-time stability diagnostic'))
  w=np.tile(np.cos(np.deg2rad(np.arange(15,55.01,.25))),281*12);w/=w.sum()
  for a in ALGS:
   key='cp_basis' if a=='cpca_ls' else 'eof_basis';A=models['early'][key]*np.sqrt(w[:,None]);B=models['late'][key]*np.sqrt(w[:,None]);cos=(A/np.linalg.norm(A,axis=0)).T@(B/np.linalg.norm(B,axis=0));ii,jj=linear_sum_assignment(-abs(cos));qa=np.linalg.qr(A,mode='reduced')[0];qb=np.linalg.qr(B,mode='reduced')[0];sv=np.linalg.svd(qa.T@qb,compute_uv=False);match.append(dict(season=s,algorithm=a,rank=17,matched_abs_cosine=float(np.mean(abs(cos[ii,jj]))),mean_principal_cos2=float(np.mean(sv**2)),worst_angle_deg=float(np.degrees(np.arccos(np.clip(sv.min(),0,1))))))
  checks.append(dict(season=s,early_late_hours=672,rank=17,status='PASS'));del models,m,raw
 m=read_model('MAM','fullseason')
 for month,filename in [('2026-03','era5_t_20260301_31.nc'),('2026-04','era5_t_20260401_30.nc')]:
  f=V4/'data/processed'/filename
  with Dataset(f) as ds:
   raw=np.asarray(ds['temperature'][:]).transpose(3,2,1,0).reshape(-1,542892);tm=np.asarray(ds['time'][:])*3600
  assert tm.min()>m['time_unix'].max()
  for r in [17,m['rank_value']]:
   print('TRANSFER',month,r,flush=True);add_scores(score_field(raw,tm,m,r),dict(season='MAM',train_phase='MAM2025_fullseason',target=month,rank=r,role='previously seen future-calendar representation; not forecast'))
  del raw
 pd.DataFrame(rows).to_csv(ROOT/'tables/temporal_representation.csv',index=False);pd.DataFrame(match).to_csv(ROOT/'tables/temporal_stability.csv',index=False)
 (ROOT/'check/representation.json').write_text(json.dumps(dict(status='PASS',rows=len(rows),stability_models=8,checks=checks,local_background_warning='Target observations fit this diagnostic background; never a causal forecast score'),indent=2)+'\n');print('REPRESENTATION_COMPLETE',flush=True)
if __name__=='__main__':main()
