"""Run only after v4 reports a verified complete March archive."""
from pathlib import Path
import concurrent.futures as cf
import json,subprocess,sys,os
ROOT=Path(__file__).resolve().parents[1];P=json.loads((ROOT/'protocol.json').read_text());MATLAB='/home/xuzf/Matlab/bin/matlab'
def execute(cmd,log):
    env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4')
    with (ROOT/'logs'/log).open('w') as f:r=subprocess.run(cmd,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,env=env)
    if r.returncode:raise RuntimeError(log+' exited '+str(r.returncode))
def calibrate(T):
    execute([MATLAB,'-batch',f"addpath('scripts'); ws_calibrate({T})"],f'calibration_T{T}.log');print('CALIBRATED',T,flush=True)
def season(s):
    for q in [q for q in P['cases'] if q['season']==s]:
        case=q['case_id']
        if not (ROOT/'results'/case/'final/complete.json').exists():execute([MATLAB,'-batch',f"addpath('scripts'); ws_fit('{case}')"],f'fit_{case}.log')
        if not (ROOT/'results'/case/'scoring_audit.json').exists():execute([sys.executable,str(ROOT/'scripts/score_windows.py'),case],f'score_{case}.log')
        print('SCORED',case,flush=True)
ts=sorted({q[k]-24 for q in P['cases'] for k in ['train_n','final_n']})
with cf.ThreadPoolExecutor(max_workers=3) as pool:list(pool.map(calibrate,ts))
with cf.ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(season,['MAM','JJA','SON','DJF']))
print('ALL_20_CASES_COMPLETE',flush=True)
