"""Resumable independent MATLAB numeric workers (not agents)."""
from pathlib import Path
import subprocess,os,json,time
ROOT=Path(__file__).resolve().parents[1]
N=24
assert json.loads((ROOT/'validation/selftest.json').read_text())['status']=='PASS'
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
ps=[]
for w in range(1,N+1):
 log=(ROOT/'logs'/f'calibration_{w:02d}.log').open('a')
 p=subprocess.Popen(['/home/xuzf/Matlab/bin/matlab','-batch',f'addpath(pwd); eastasia.calibration_worker({w},{N});'],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,env=env)
 ps.append(p);log.close()
(ROOT/'logs/calibration_pids.json').write_text(json.dumps([p.pid for p in ps]))
codes=[p.wait() for p in ps]
(ROOT/'logs/calibration_workers_status.json').write_text(json.dumps({'status':'COMPLETE' if all(c==0 for c in codes) else 'FAILED','exit_codes':codes},indent=2))
raise SystemExit(any(c!=0 for c in codes))
