"""Score each completed window once, at most three independent processes."""
from pathlib import Path
import concurrent.futures as cf
import subprocess,sys,os,time,json
ROOT=Path(__file__).resolve().parents[1];P=json.loads((ROOT/'protocol.json').read_text())
pending={s['case_id'] for s in P['cases'] if s['window']!='original'}
def score(case):
    env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4')
    with open(ROOT/'logs'/f'score_{case}.log','w') as f:
        r=subprocess.run([sys.executable,str(ROOT/'scripts/score_windows.py'),case],stdout=f,stderr=subprocess.STDOUT,env=env)
    return case,r.returncode
with cf.ThreadPoolExecutor(max_workers=3) as ex:
    jobs={};start=time.monotonic()
    while pending or jobs:
        for case in sorted(pending.copy()):
            if (ROOT/'results'/case/'scoring_audit.json').exists():pending.remove(case);continue
            if len(jobs)<3 and (ROOT/'results'/case/'final/complete.json').exists():
                pending.remove(case);jobs[ex.submit(score,case)]=case;print('START',case,flush=True)
        for fut in list(jobs):
            if fut.done():
                case,code=fut.result();print('FINISH',case,code,flush=True);jobs.pop(fut)
        if time.monotonic()-start>3600:raise RuntimeError('Windows still pending: '+','.join(pending))
        if pending or jobs:time.sleep(5)
print('ALL_SCORED',flush=True)
