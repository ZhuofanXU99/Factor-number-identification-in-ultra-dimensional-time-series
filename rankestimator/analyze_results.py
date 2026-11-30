"""Independent audits and reporting statistics; all simulated draws/estimators are MATLAB."""
from pathlib import Path
import numpy as np, pandas as pd, json, hashlib, itertools
from scipy.io import loadmat
from scipy.stats import beta, binomtest
def read_csv(path):
 return pd.read_csv(path,keep_default_na=False,na_values=['NaN','nan'])
root=Path(__file__).resolve().parent;out=root/'results'/'er_vs_loger_alpha'
R=read_csv(out/'replicate_results.csv').rename(columns={'case':'caseId','xCase':'caseId'})
S=read_csv(out/'rank_summary.csv').rename(columns={'xCase':'caseId'})
C=read_csv(out/'reconstruction_replicates.csv');CS=read_csv(out/'reconstruction_summary.csv');K=read_csv(out/'calibration_summary.csv')
tiers=set(R.tier);assert len(R)==18900*len(tiers) and len(C)==2000*len(tiers)
assert {'historical','goe_refined'}.issubset(tiers)
assert set(R.family)=={'main','null','cp'} and len(S)==153*len(tiers)
assert R.groupby('family').size().to_dict()==dict(main=10800*len(tiers),null=7200*len(tiers),cp=900*len(tiers))
assert (R.groupby(['family','caseId','size','rep','tier']).size()==9).all()
assert (R.correct+R.under+R.over==1).all() and (R.numericalStatus=='ok').all()
# Every exported summary is independently recomputed with no removed datasets.
keys=['family','caseId','size','T','tier','method','alpha']
g=R.groupby(keys,sort=True)
re=g.agg(N=('correct','size'),correctPct=('correct',lambda x:100*x.mean()),underPct=('under',lambda x:100*x.mean()),overPct=('over',lambda x:100*x.mean()),meanRank=('rHat','mean'),sdRank=('rHat','std'),meanStopLag=('stopLag','mean'),lowerDetMean=('lowerDet','mean'),upperDetMean=('upperDet','mean')).reset_index()
z=S.merge(re,on=keys,suffixes=('','_check'),validate='one_to_one');maxdiff=0
for k in ['N','correctPct','underPct','overPct','meanRank','sdRank','meanStopLag','lowerDetMean','upperDetMean']:
 diff=np.max(np.abs(z[k]-z[k+'_check']));maxdiff=max(maxdiff,float(diff));assert diff<1e-10
# Original paper numerical baseline is frozen and must match exactly.
expected=np.array([[82,100,100,100],[97,94,99,100],[98,100,100,100]])
baseline=S.query("family=='main' and tier=='historical' and method=='loger' and alpha==0.05").pivot(index='caseId',columns='T',values='correctPct').values
assert np.allclose(baseline,expected)
# Independent vectorized branch/scan implementation checks every result (including CP).
def replay(up,lo,method,c,xi):
 def branches(x):
  if method=='loger':
   L=np.log1p(np.maximum(x[:,:9]/2-1,0));r=np.argmin((L[:,1:]+c)/(L[:,:-1]+c),axis=1)+1;r[L[:,0]<=c]=0;return r
  run=1 if method=='er1' else 3;t=x[:,1:]/x[:,:-1];ok=np.stack([np.all(t[:,j:j+run]>xi,axis=1) for j in range(9)],axis=1)
  return np.where(ok.any(axis=1),ok.argmax(axis=1),8)
 rp,rm=branches(up),branches(lo);chi=np.full(24,np.inf)
 for h in range(24):
  if rp[h]==rm[h]:chi[h]=0 if rp[h]==0 else np.max(abs(up[h,:rp[h]]-lo[h,:rm[h]]))
 hits=np.flatnonzero(chi<=.1);stop=hits[0] if len(hits) else 23
 U=rp+rm
 return max(rp[stop],rm[stop]),stop+1,('accepted' if len(hits) else 'terminal'),max(max(np.maximum(rp,rm)),max(U)-min(U)),max(U)
threshold={(x.tier,x.size,x.alpha):(x.c,x.xi) for x in K.itertuples()};checked=0
for file,x in R.groupby('spectraFile',sort=True):
 sp=loadmat(file,simplify_cells=True)['result']['sp'];up=sp['upper'];lo=sp['lower'];assert up.shape==(24,12) and np.min(up)>0 and np.min(lo)>0
 for row in x.itertuples():
  c,xi=threshold[(row.tier,row.size,row.alpha)];v=replay(up,lo,row.method,c,xi)
  assert v==(row.rHat,row.stopLag,row.scanStatus,row.lowerDet,row.upperDet),(file,row.method,row.alpha,v)
  checked+=1
print('Independent spectral replay verified',checked,flush=True)
# Exact Clopper-Pearson intervals for actual pure-noise false-positive rates.
def cpint(k,n):return (0 if k==0 else beta.ppf(.025,k,n-k+1),1 if k==n else beta.ppf(.975,k+1,n-k))
null=[]
for key,x in R[R.family=='null'].groupby(['tier','T','method','alpha']):
 k=int((x.rHat>0).sum());n=len(x);a,b=cpint(k,n);kg=int(x.anyPositiveBranch.sum());ga,gb=cpint(kg,n)
 null.append(dict(zip(['tier','T','method','alpha'],key))|dict(N=n,falsePositiveCount=k,falsePositivePct=100*k/n,ciLowPct=100*a,ciHighPct=100*b,anyPositiveBranchPct=100*kg/n,branchCiLowPct=100*ga,branchCiHighPct=100*gb))
N=pd.DataFrame(null);N.to_csv(out/'null_validation.csv',index=False)
# Paired bootstrap and exact McNemar. CI is conditional on the calibration pools.
rng=np.random.default_rng(20261030);pairs=[]
def contrast(x,y,label,meta):
 x=x.sort_values('rep');y=y.sort_values('rep');assert np.array_equal(x.rep,y.rep)
 a=x.correct.to_numpy();b=y.correct.to_numpy();d=a-b;n=len(d);idx=rng.integers(n,size=(5000,n));boot=d[idx].mean(axis=1)*100
 gain=int(((a==1)&(b==0)).sum());loss=int(((a==0)&(b==1)).sum())
 return meta|dict(comparison=label,N=n,differencePP=100*d.mean(),ciLowPP=np.quantile(boot,.025),ciHighPP=np.quantile(boot,.975),gain=gain,loss=loss,discordant=gain+loss,mcNemarP=binomtest(gain,gain+loss).pvalue if gain+loss else 1.0)
for key,x in R[R.family.isin(['main','cp'])].groupby(['family','caseId','T','tier']):
 meta=dict(zip(['family','caseId','T','tier'],key))
 for alpha in [.05,.005,.001]:
  for a,b in [('loger','er1'),('loger','er3'),('er3','er1')]:
   pairs.append(contrast(x[(x.method==a)&(x.alpha==alpha)],x[(x.method==b)&(x.alpha==alpha)],f'{a} - {b}',meta|dict(alpha=alpha)))
 for method in ['loger','er1','er3']:
  for alpha in [.005,.001]:
   pairs.append(contrast(x[(x.method==method)&(x.alpha==alpha)],x[(x.method==method)&(x.alpha==.05)],f'{method}: {alpha} - 0.05',meta|dict(alpha=alpha)))
P=pd.DataFrame(pairs);P.to_csv(out/'paired_comparison.csv',index=False)
# Paired mean HS changes relative to the oracle, finite iteration-limit values retained.
cp_pairs=[]
for key,x in C.groupby(['tier','algorithm']):
 oracle=x[x.method=='oracle'].sort_values('rep')
 for (m,a),y in x[x.method!='oracle'].groupby(['method','alpha']):
  y=y.sort_values('rep');d=y.signalHS.to_numpy()-oracle.signalHS.to_numpy();boot=d[rng.integers(100,size=(10000,100))].mean(axis=1)
  cp_pairs.append(dict(tier=key[0],algorithm=key[1],method=m,alpha=a,N=100,meanHSExcess=d.mean(),ciLow=np.quantile(boot,.025),ciHigh=np.quantile(boot,.975)))
pd.DataFrame(cp_pairs).to_csv(out/'reconstruction_paired.csv',index=False)
# Calibration order-statistic uncertainty: attained tail mass over hypothetical pools.
qrows=[]
for row in K.itertuples():
 for fam,n,k in [('actual',row.actualB,row.logOrderIndex),('goe',row.goeM,row.erOrderIndex)]:
  a,b=(n+1-k,k) if fam=='actual' else (k,n+1-k)
  lo,hi=beta.ppf([.025,.975],a,b)
  qrows.append(dict(tier=row.tier,T=row.T,alpha=row.alpha,family=fam,n=n,k=k,meanAttainedTail=a/(a+b),tail95Low=lo,tail95High=hi))
pd.DataFrame(qrows).to_csv(out/'quantile_uncertainty.csv',index=False)
# Nested pools isolate calibration precision and alpha changes.
changes=[]
for key,x in R[R.family=='main'].groupby(['caseId','T','method','alpha']):
 base=x[x.tier=='historical'].sort_values('rep');mid=x[x.tier=='goe_refined'].sort_values('rep');end=x[x.tier==('refined' if 'refined' in tiers else 'goe_refined')].sort_values('rep')
 changes.append(dict(zip(['caseId','T','method','alpha'],key))|dict(histAccuracy=100*base.correct.mean(),goeAccuracy=100*mid.correct.mean(),refinedAccuracy=100*end.correct.mean(),goeChangedRanks=int((base.rHat.to_numpy()!=mid.rHat.to_numpy()).sum()),actualChangedRanks=int((mid.rHat.to_numpy()!=end.rHat.to_numpy()).sum())))
pd.DataFrame(changes).to_csv(out/'calibration_sensitivity.csv',index=False)
# Alpha direction at the final scan is diagnostic, not an asserted monotonicity.
nonmono=[]
for key,x in R.groupby(['family','tier','method']):
 piv=x.pivot(index=['caseId','T','rep'],columns='alpha',values='rHat');a=piv[[.05,.005,.001]].to_numpy();d=np.diff(a,axis=1)
 nonmono.append(dict(zip(['family','tier','method'],key))|dict(N=len(a),finalRankIncreaseOnAlphaDecrease=int((d>0).any(axis=1).sum()),rankChangesOnAlphaDecrease=int((d!=0).any(axis=1).sum())))
pd.DataFrame(nonmono).to_csv(out/'alpha_final_rank_diagnostics.csv',index=False)
# Macro averages are descriptive across 12 equally replicated design cells.
A=R[R.family=='main'].groupby(['tier','method','alpha']).agg(N=('correct','size'),correctPct=('correct',lambda x:100*x.mean()),underPct=('under',lambda x:100*x.mean()),overPct=('over',lambda x:100*x.mean())).reset_index()
A.to_csv(out/'overall_summary.csv',index=False)
# CP reconstruction and errors independent aggregation.
maxcp=0
for row in CS.itertuples():
 mask=(C.tier==row.tier)&(C.algorithm==row.algorithm)&(C.method==row.method)
 if row.method!='oracle':mask&=(C.alpha==row.alpha)
 x=C[mask];assert len(x)==100 and x.finite.all()
 for metric in ['angle','signalHS','logAngle','logSignalHS']:
  diff=abs(x[metric].mean()-getattr(row,metric+'Mean'));maxcp=max(maxcp,diff);assert diff<1e-9
assert np.array_equal(C[C.method=='oracle'].fitRank.unique(),[3])
summary=dict(passed=True,completedTiers=sorted(tiers),rankRecords=len(R),reconstructionRecords=len(C),independentSpectralReplays=checked,maxSummaryDifference=maxdiff,maxReconstructionSummaryDifference=maxcp,allFiniteReconstruction=bool(C.finite.all()),originalBaseline=baseline.tolist(),allExpectedJobsPresent=True)
(out/'independent_audit.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2),flush=True)
