#!/usr/bin/env python3
"""Independent verification of MATLAB-produced tables and provenance."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]; BASE=ROOT.parents[1]
J=BASE/'v3_combineHanCPandRankestimator/loger_cp_joint'
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for chunk in iter(lambda:f.read(1<<20),b''):h.update(chunk)
 return h.hexdigest()
report={'passed':False,'rank_profiles':{},'joint_profiles':{},'legacy_unchanged':{}}
for profile in ['paper','stress']:
 d=ROOT/'results'/f'{profile}_max_v3'; r=pd.read_csv(d/'replicates_max_v3.csv');s=pd.read_csv(d/'summary_max_v3.csv')
 a=r.count_plus.to_numpy(); b=r.count_minus.to_numpy()
 assert np.array_equal(r.rank_min,np.minimum(a,b));assert np.array_equal(r.rank_avgceil,(a+b+1)//2);assert np.array_equal(r.rank_max,np.maximum(a,b))
 assert (r.rank_min<=r.rank_avgceil).all() and (r.rank_avgceil<=r.rank_max).all()
 assert (r.loc[r.accepted==1,'rank_min']==r.loc[r.accepted==1,'rank_max']).all()
 assert ((r.rank_min!=r.rank_max)<=((r.status=='terminal') & ~r.counts_equal.astype(bool))).all()
 for _,q in s.iterrows():
  z=r[r.scenario_id==q.scenario_id]
  if q.stratum=='accepted':z=z[z.accepted==1]
  elif q.stratum=='terminal_equal':z=z[(z.status=='terminal')&z.counts_equal.astype(bool)]
  elif q.stratum=='terminal_unequal':z=z[(z.status=='terminal')&~z.counts_equal.astype(bool)]
  assert len(z)==q.N
  if len(z)==0:continue
  k=z['rank_'+q.rank_aggregation];target=z.rank_target
  for key,expected in dict(mean_rank=k.mean(),correct=(k==target).mean(),under=(k<target).mean(),over=(k>target).mean(),MAE=abs(k-target).mean(),MSE=((k-target)**2).mean()).items():
   assert np.isclose(q[key],expected,rtol=1e-12,atol=1e-12),(key,q.scenario_id)
  assert np.isclose(q.correct+q.under+q.over,1)
 legacy=pd.read_csv(BASE/f'v2_rankestimator/loger_project/results/{profile}_codex_v1/replicates.csv')
 key=['caseName','sizeId','rep','calibration','variant'];v=r.rename(columns={'replicate_id':'rep'}).merge(legacy,on=key,validate='one_to_one',suffixes=('','_old'))
 assert len(v)==len(r)==len(legacy);assert (v.rank_min==v.rs).all();assert (v.stop_lag==v.stopLag).all();assert (v.status==v.status_old).all()
 for _,q in pd.read_csv(d/'source_manifest_max_v3.csv').iterrows():assert sha(q.file)==q.sha256
 report['rank_profiles'][profile]={'records':len(r),'summaries':len(s),'exact_legacy_min':True}
for profile in ['uhd_positive_ar','uhd']:
 d=J/'results'/f'{profile}_max_v3';r=pd.read_csv(d/'rank_trials_max_v3.csv');f=pd.read_csv(d/'joint_trials_max_v3.csv')
 old=pd.read_csv(BASE/f'v2_combineHanCPandRankestimator/loger_cp_joint/results/{profile}/joint_trials.csv')
 for _,row in f.iterrows():
  a=old[(old.jobId==row.jobId)&(old.policy==row.source_policy)&(old.algorithm==row.algorithm)]
  assert len(a)==1;a=a.iloc[0]
  assert row.rank_requested==row.rank_used==row.fitRank==a.fitRank
  for k in ['angle','signalHS','covHS','lagHS','iterations','converged','fitSeconds']:
   assert np.isclose(row[k],a[k],equal_nan=True,rtol=1e-12,atol=1e-12),(profile,row.rep,k)
  assert row.status==a.status
  if row.rank_aggregation!='oracle':
   rank=r[(r.jobId==row.jobId)&(r.variant==row.variant)].iloc[0]
   assert row.fitRank==rank['rank_'+row.rank_aggregation]
 for _,q in pd.read_csv(d/'source_manifest_max_v3.csv').iterrows():assert sha(q.file)==q.sha256
 for comparison in ['min','avgceil','oracle']:
  for variant in ['cal','infl']:
   for alg in ['cpca','hope']:
    x=f[(f.rank_aggregation==comparison)&(f.variant==variant)&(f.algorithm==alg)].sort_values('rep')
    y=f[(f.rank_aggregation=='max')&(f.variant==variant)&(f.algorithm==alg)].sort_values('rep')
    assert len(x)==len(y)==100;assert np.array_equal(x.rep,y.rep)
 report['joint_profiles'][profile]={'rank_records':len(r),'fit_records':len(f),'actual_rank_fit_match':True}
for old,new in [('v2_rankestimator/loger_project','v3_rankestimator/loger_project'),('v2_combineHanCPandRankestimator/loger_cp_joint','v3_combineHanCPandRankestimator/loger_cp_joint')]:
 m=json.loads((BASE/new/'validation/legacy_source_sha256.json').read_text())
 for file,h in m.items():assert sha(BASE/old/file)==h
 report['legacy_unchanged'][old]=len(m)
for rep in [3,51]:
 r=pd.read_csv(J/f'validation/refit_rep{rep:04d}_max_v3/refit_comparison_max_v3.csv');assert (r.passed==1).all();assert r.max_error_difference.max()==0
 assert not list((J/f'validation/refit_rep{rep:04d}_max_v3/data').rglob('*.bin'))
source=BASE/'v2_combineHanCPandRankestimator/loger_cp_joint/results/uhd_positive_ar/figure_correct/publication_100'
fixed=pd.read_csv(J/'results/uhd_positive_ar_max_v3/unaffected_fixed_rank_trials.csv')
sweep=pd.read_csv(source/'rank_sweep_mean_log_summary.csv')
for _,q in sweep.iterrows():
 z=fixed[(fixed.algorithm==q.algorithm)&(fixed.policy==f'fixed_R{int(q["rank"])}')]
 assert len(z)==100
 vals=np.log(np.maximum(z[q.metric],1e-12))
 assert np.isclose(vals.mean(),q.meanLogError,rtol=1e-12,atol=1e-12)
 assert np.isclose(vals.std(ddof=1)/10,q.logErrorMCSE,rtol=1e-12,atol=1e-12)
for ext in ['png','pdf','fig']:
 assert sha(source/f'uhd_rank_sweep_signalHS.{ext}')==sha(J/f'results/uhd_positive_ar_max_v3/figure3_fixed_rank_unchanged.{ext}')
report['figure3_full100_verified']=True
report['regeneration_samples']=len(pd.read_csv(ROOT/'validation/regeneration_max_v3.csv'))
report['joint_refit_models']=8
report['passed']=True
(ROOT/'validation/independent_artifact_audit_max_v3.json').write_text(json.dumps(report,indent=2))
(J/'validation/independent_artifact_audit_max_v3.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
