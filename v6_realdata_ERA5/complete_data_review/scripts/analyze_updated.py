"""Independent replay, paired forecast summaries, and origin-date diagnostics."""
from pathlib import Path
import json,hashlib,shutil
import numpy as np
import pandas as pd
from scipy.io import loadmat
from score_updated import ROOT,P,read_model,projected,quadratic_loss,make_design
SEASONS=['MAM','JJA','SON','DJF'];ALGS=['cpca_ls','eof'];V6=ROOT.parent;checks=[]
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(8<<20),b''):h.update(b)
 return h.hexdigest()
def rawdata(s):
 meta=json.loads((ROOT/f'cache/{s}/metadata.json').read_text());raw=np.memmap(meta['binary_path'],dtype='<f4',mode='r',shape=(meta['n'],meta['d']))
 return raw,meta
def replay(s):
 folder=ROOT/f'results/{s}/fullseason';z=loadmat(folder/'selection.mat',simplify_cells=True);sp=z['sp'];ranks=pd.read_csv(folder/'rank.csv');logs=pd.read_csv(folder/'loger.csv');cap=int(z['cap'])
 eta=loadmat(z['calfile'],simplify_cells=True)['eta'];cals=loadmat(z['logpool'],simplify_cells=True)['calibration_M']
 def er(x,xi):
  ratios=x[1:]/x[:-1];hit=np.flatnonzero(np.convolve((ratios>xi).astype(int),np.ones(3,dtype=int),'valid')==3);assert len(hit) and hit[0]<=cap;return int(hit[0])
 def lg(x,c,limit):
  L=np.log(np.maximum(1,x/2));return 0 if L[0]<=c else int(np.argmin((L[1:limit+1]+c)/(L[:limit]+c)))+1
 for table,method in [(ranks,'er3'),(logs,'loger')]:
  for q in table.itertuples():
   if method=='er3':
    xi=np.sort(eta)[int(np.ceil(99999*q.alpha))-1];assert abs(xi-q.xi)<1e-14;rp=[er(x,xi) for x in sp['upper']];rm=[er(x,xi) for x in sp['lower']]
   else:
    ct=max(np.sort(cals)[int(np.ceil(500*(1-q.alpha)))-1],sp['T']**(-2/3)/2);assert abs(ct-q.cT)<1e-14;rp=[lg(x,ct,q.rbar) for x in sp['upper']];rm=[lg(x,ct,q.rbar) for x in sp['lower']]
   chi=[np.max(np.abs(u[:a]-l[:a])) if a==b and a else (0 if a==b else np.inf) for u,l,a,b in zip(sp['upper'],sp['lower'],rp,rm)];hits=np.flatnonzero(np.asarray(chi)<=.1);stop=hits[0] if len(hits) else 23;rank=rp[stop] if len(hits) else max(rp[-1],rm[-1]);assert rank==q.rank
   path=pd.read_csv(folder/('paths.csv' if method=='er3' else 'loger_paths.csv'));path=path[np.isclose(path.alpha,q.alpha)]
   if method=='loger':path=path[path.rbar==q.rbar]
   np.testing.assert_array_equal(path.rPlus,rp);np.testing.assert_array_equal(path.rMinus,rm)
 checks.append(dict(season=s,check='ER3 and LogER full-spectrum paths and order quantiles',configurations=len(ranks)+len(logs),status='PASS'))
 return ranks,logs
def independent_forecast(s):
 folder=ROOT/f'results/{s}';raw,meta=rawdata(s);arc=np.load(folder/'forecast_factors.npz');m=read_model(s,'final');n=m['n'];vg=pd.read_csv(folder/'validation_grid.csv');ch=json.loads((folder/'chosen_parameters.json').read_text());mx=0.;mp=0.
 audit=json.loads((folder/'scoring_audit.json').read_text());assert audit['status']=='PASS' and audit['protocol_sha256']==digest(ROOT/'protocol.json')
 for phase in ['fullseason','early','late','development','final']:
  model=read_model(s,phase);offset=meta['n']-model['n'] if phase=='late' else 0;ix=[0,10000,150000,meta['d']-1];coef=np.linalg.lstsq(model['design'],np.asarray(raw[offset:offset+model['n'],ix],float),rcond=None)[0].T;err=float(abs(coef-model['background'][ix]).max());assert err<1e-8
  checks.append(dict(season=s,phase=phase,check='Raw-temperature independent background OLS',max_error=err,status='PASS'))
 for a in ALGS:
  for sel in P['selectors']:
   key=a+'__'+sel;F=arc[key+'__scores'];mu=arc[key+'__mu'];sd=arc[key+'__scale'];beta=arc[key+'__beta'];order=int(arc[key+'__p']);lam=float(arc[key+'__ridge']);z=(F[:n]-mu)/sd
   best=vg[(vg.algorithm==a)&(vg.selector==sel)&vg.stable].sort_values(['validation_MSE','ar_order','ridge'],ascending=[True,True,False]).iloc[0];assert ch[key]['ar_order']==best.ar_order and ch[key]['ridge']==best.ridge
   for j in range(F.shape[1]):
    D=np.column_stack([np.ones(n-order)]+[z[order-k:n-k,j] for k in range(1,order+1)]);b=np.linalg.lstsq(np.vstack([D/np.sqrt(n-order),np.diag([0]+[np.sqrt(lam)]*order)]),np.r_[z[order:,j]/np.sqrt(n-order),np.zeros(order+1)],rcond=None)[0];mx=max(mx,float(abs(b-beta[j]).max()))
   for i in [0,25,51]:
    origin=arc['origins'][i];history=list((F[origin-order+1:origin+1]-mu)/sd)
    for h in range(1,25):history.append(beta[:,0]+np.sum(beta[:,1:]*np.array(history[-order:][::-1]).T,axis=1))
    mp=max(mp,float(abs(np.asarray(history[-1])*sd+mu-arc[key+'__pred'][i,1]).max()))
 assert mx<1e-7 and mp<1e-8
 old=pd.read_csv(V6/f'full_spring_backtest/results/{s}_full/forecast_metrics.csv');now=pd.read_csv(folder/'forecast_metrics.csv')
 for a in ALGS+['persistence','seasonal24','background']:
  oldrows=old[old.algorithm==a].sort_values('horizon');newrows=now[(now.algorithm==a)&now.selector.isin(['ER3','baseline'])].sort_values('horizon');np.testing.assert_allclose(newrows.weighted_MSE_K2,oldrows.weighted_MSE_K2,rtol=1e-12)
 checks.append(dict(season=s,check='Independent AR ridge, recursion, validation choice and previous complete-data reproduction',max_beta_error=mx,max_prediction_error=mp,status='PASS'))
 # All quantities below are computed at exactly the 52 scored 24h targets.
 z=projected(raw,meta,m,meta['n']);oo=arc['origins'];target=oo+24;norigin=len(oo);rows=[]
 for a in ALGS:
  key=a+'__ER3';r=m['rank_value'];fp=arc[key+'__pred'][:,1];fo=arc[key+'__scores'][target];delta=fp-fo;wg=z['wg'][a][:r,:r];wc=z['wcross'][a][target-n,:r]
  representation=quadratic_loss(fo,oo,24,m,z,a);factor=np.einsum('oi,ij,oj->o',delta,wg,delta);cross=-2*np.sum(delta*(wc-fo@wg),axis=1);total=representation+factor+cross;truthloss=pd.read_csv(folder/'origin_losses.csv');saved=truthloss[(truthloss.algorithm==a)&(truthloss.selector=='ER3')&(truthloss.horizon==24)].weighted_MSE_K2.to_numpy();np.testing.assert_allclose(total,saved,rtol=1e-10,atol=1e-10)
  for i in range(norigin):rows.append(dict(season=s,algorithm=a,origin_unix=arc['origin_unix'][i],day=i//4+1,representation_MSE=representation[i],factor_MSE=factor[i],weighted_cross_term=cross[i],total_MSE=total[i],background_MSE=z['energy'][target[i]-n]))
 checks.append(dict(season=s,check='Weighted representation/factor/cross-term decomposition',status='PASS'))
 return rows
def main():
 tables={k:[] for k in ['forecast_metrics','origin_losses','by_level','representation_metrics','validation_grid']};ranks=[];logs=[];recon=[];decomp=[]
 for s in SEASONS:
  print('VALIDATE',s,flush=True);r,l=replay(s);ranks.append(r);logs.append(l);recon.append(pd.read_csv(ROOT/f'results/{s}/fullseason/reconstruction.csv'));decomp+=independent_forecast(s)
  for key in tables:tables[key].append(pd.read_csv(ROOT/f'results/{s}/{key}.csv'))
 for k,v in tables.items():tables[k]=pd.concat(v,ignore_index=True);tables[k].to_csv(ROOT/f'tables/{k}.csv',index=False)
 pd.concat(ranks).to_csv(ROOT/'tables/rank.csv',index=False);pd.concat(logs).to_csv(ROOT/'tables/loger.csv',index=False);pd.concat(recon).to_csv(ROOT/'tables/reconstruction.csv',index=False);pd.DataFrame(decomp).to_csv(ROOT/'tables/forecast_decomposition.csv',index=False)
 loss=tables['origin_losses'];metrics=tables['forecast_metrics'];rng=np.random.default_rng(20261103);intervals=[];paired=[];daily=[];segments=[]
 for s in SEASONS:
  q=loss[(loss.season==s)&(loss.horizon==24)].copy();q['day']=(q.origin_unix-q.origin_unix.min())//86400+1;b=q[q.algorithm=='persistence'].sort_values('origin_unix').weighted_MSE_K2.to_numpy();inds=((rng.integers(52,size=(2000,5,1))+np.arange(12))%52).reshape(2000,-1)[:,:52]
  for (a,sel),g in q.groupby(['algorithm','selector']):
   g=g.sort_values('origin_unix');v=g.weighted_MSE_K2.to_numpy();skill=1-v[inds].mean(axis=1)/b[inds].mean(axis=1);ci=np.quantile(skill,[.025,.975]);intervals.append(dict(season=s,algorithm=a,selector=sel,skill_lo=ci[0],skill_hi=ci[1]))
   if sel!='baseline':
    ref=q[(q.algorithm==a)&(q.selector=='ER3')].sort_values('origin_unix').weighted_MSE_K2.to_numpy();delta=np.sqrt(ref[inds].mean(axis=1))-np.sqrt(v[inds].mean(axis=1));lo,hi=np.quantile(delta,[.025,.975]);paired.append(dict(season=s,algorithm=a,comparator=sel,delta_ER3_minus_fixed_RMSE=np.sqrt(ref.mean())-np.sqrt(v.mean()),lo=lo,hi=hi))
   if sel in ['ER3','baseline']:
    for day,gday in g.groupby('day'):
     bday=q[(q.algorithm=='persistence')&(q.day==day)].weighted_MSE_K2.mean();daily.append(dict(season=s,algorithm=a,day=day,origin_date=pd.to_datetime(gday.origin_unix.iloc[0],unit='s',utc=True).strftime('%Y-%m-%d'),RMSE=np.sqrt(gday.weighted_MSE_K2.mean()),skill=1-gday.weighted_MSE_K2.mean()/bday))
    for part,mask in [('first6',g.day<=6),('last7',g.day>6)]:
     vv=g.loc[mask].weighted_MSE_K2.to_numpy();bb=b[:24] if part=='first6' else b[24:];segments.append(dict(season=s,algorithm=a,part=part,n_origins=len(vv),RMSE=np.sqrt(vv.mean()),skill=1-vv.mean()/bb.mean()))
 main=metrics[metrics.horizon==24].merge(pd.DataFrame(intervals),on=['season','algorithm','selector']);main.to_csv(ROOT/'tables/forecast_24h.csv',index=False)
 for k,rows in [('rank_forecast_differences',paired),('daily_24h',daily),('early_late_forecast',segments)]:pd.DataFrame(rows).to_csv(ROOT/f'tables/{k}.csv',index=False)
 # Complete-data window sweep is already the exact requested data/design.
 win=V6/'full_spring_backtest';assert json.loads((win/'validation/independent_checks.json').read_text())['status']=='PASS'
 for name in ['window_24h','validation_selected_windows','test_best_windows_diagnostic','paired_window_changes','windows','spring_history']:
  shutil.copyfile(win/f'tables/{name}.csv',ROOT/f'tables/{name}.csv')
 (ROOT/'check/independent.json').write_text(json.dumps(dict(status='PASS',checks=checks,forecast_models=32,window_models=40,protocol_sha256=digest(ROOT/'protocol.json')),indent=2)+'\n');print('ANALYSIS_COMPLETE',flush=True)
if __name__=='__main__':main()
