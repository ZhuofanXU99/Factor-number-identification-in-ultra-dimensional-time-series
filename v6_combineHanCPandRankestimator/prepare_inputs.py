"""Freeze inputs and numerical dependencies, with exact same-sample checks."""
from pathlib import Path
import json,hashlib,shutil
import numpy as np
import pandas as pd
from scipy.io import loadmat

ROOT=Path(__file__).resolve().parent;P=ROOT.parent
V6=P/'v6_rankestimator';OLD=P/'v2_combineHanCPandRankestimator/loger_cp_joint/results/uhd_positive_ar'
V3=P/'v3_combineHanCPandRankestimator/loger_cp_joint'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def same(a,b):
    if isinstance(a,dict):return isinstance(b,dict) and a.keys()==b.keys() and all(same(a[k],b[k]) for k in a)
    if isinstance(a,(list,tuple)):return isinstance(b,(list,tuple)) and len(a)==len(b) and all(same(x,y) for x,y in zip(a,b))
    if isinstance(a,np.ndarray) or isinstance(b,np.ndarray):
        a=np.asarray(a);b=np.asarray(b)
        return a.shape==b.shape and (np.array_equal(a,b,equal_nan=True) if a.dtype.kind in 'biufc' else np.array_equal(a,b))
    return a==b or (isinstance(a,(float,np.floating)) and isinstance(b,(float,np.floating)) and np.isnan(a) and np.isnan(b))

def main():
    for f in ['inputs/cp','inputs/original_jobs','dependencies','results','validation','logs','reports']:(ROOT/f).mkdir(parents=True,exist_ok=True)
    records=[]
    def copy(source,dest):
        source=Path(source);dest=ROOT/dest;dest.parent.mkdir(parents=True,exist_ok=True)
        if dest.exists():assert sha(source)==sha(dest),f'Existing snapshot differs: {dest}'
        else:shutil.copy2(source,dest)
        records.append(dict(source=str(source),local=str(dest.relative_to(ROOT)),sha256=sha(source)))
    for f in sorted((V6/'dependencies').rglob('*.m')):copy(f,Path('dependencies')/f.relative_to(V6/'dependencies'))
    for f in ['er_branch.m','scan_method.m','loger_branch_v6.m']:copy(V6/f,Path('dependencies')/f)
    copy(V6/'results/er_vs_loger_alpha/calibration_pools.mat','inputs/calibration_pools.mat')
    copy(OLD/'configuration.mat','inputs/original_configuration.mat')
    copy(V3/'results/uhd_positive_ar_max_v3/joint_trials_max_v3.csv','inputs/figure4_loger_reference.csv')
    copy(V6/'results/er_vs_loger_alpha/reconstruction_replicates.csv','inputs/v6_reconstruction_reference.csv')
    copy(V6/'results/er_vs_loger_alpha/replicate_results.csv','inputs/v6_rank_reference.csv')
    copy(V3/'Plot_Figure4_Cal_Max_V3.m','inputs/Plot_Figure4_reference.m.txt')
    records.append(dict(source=str(V6/'main.pdf'),local=None,sha256=sha(V6/'main.pdf')))
    checks=[]
    for rep in range(1,101):
        source=V6/f'results/er_vs_loger_alpha/cp/job_{rep:05d}.mat';old=OLD/f'jobs/uhd_s2_rep{rep:04d}.mat'
        a=loadmat(source,simplify_cells=True)['result'];b=loadmat(old,simplify_cells=True)['bundle'];fixed=[x for x in b['rows'] if x['policy'].startswith('fixed_R')]
        assert a['rep']==b['job']['rep']==rep and a['seed']==b['job']['seed']==720261009+rep
        assert a['baselineMatched']==1 and a['numericalStatus']=='ok' and same(a['fixedFits'],fixed)
        assert len(fixed)==12 and set(x['fitRank'] for x in fixed)==set(range(1,7))
        for x in fixed:assert x['seed']==a['seed'] and x['nObs']==344 and x['fitLag']==1 and x['d']==3072000
        copy(source,f'inputs/cp/job_{rep:05d}.mat');copy(old,f'inputs/original_jobs/rep_{rep:04d}.mat')
        checks.append(dict(rep=rep,seed=a['seed'],all_12_fixed_fit_records_exact=True,baselineMatched=True))
    manifest=ROOT/'validation/source_manifest.json'
    if manifest.exists():assert json.loads(manifest.read_text())==records
    else:manifest.write_text(json.dumps(records,indent=2)+'\n')
    pd.DataFrame(checks).to_csv(ROOT/'validation/input_audit.csv',index=False)
    print(f'Frozen {len(records)} sources; all 100 same-observation samples and 1200 original fit records checked.')

if __name__=='__main__':main()
