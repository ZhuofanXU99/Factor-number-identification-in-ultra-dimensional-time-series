#!/usr/bin/env python3
"""Launch separate MATLAB processes, each with exclusive output (no PCT needed)."""
import argparse, subprocess, pathlib, time, json
p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=3);p.add_argument('--threads',type=int,default=8)
p.add_argument('--first-job',type=int,default=3);p.add_argument('--profile',default='uhd',choices=['uhd','uhd500','uhd_h1']);a=p.parse_args()
root=pathlib.Path(__file__).resolve().parents[1]; logs=root/'validation/native';logs.mkdir(parents=True,exist_ok=True)
started=time.time(); jobs=[]
for u in range(1,a.workers+1):
    path=logs/f'{a.profile}_worker_{u}.log'; f=path.open('a')
    cmd=f"maxNumCompThreads({a.threads}); Run_Joint_WorkUnit('{a.profile}',{u},{a.workers},{a.first_job});"
    proc=subprocess.Popen(['matlab','-batch',cmd],cwd=root,stdout=f,stderr=subprocess.STDOUT)
    jobs.append((proc,f)); print(f'unit {u}: PID={proc.pid}, log={path}',flush=True)
rc=[]
for proc,f in jobs: rc.append(proc.wait());f.close()
report={'returncodes':rc,'wallSeconds':time.time()-started,'workers':a.workers,'threadsPerWorker':a.threads,'firstJob':a.first_job}
(logs/f'{a.profile}_workers.json').write_text(json.dumps(report,indent=2))
if any(rc): raise SystemExit('Worker failed; inspect logs. Saved jobs are resumable.')
cmd=f"maxNumCompThreads({a.threads}); deps=Setup_LogER_CP(); c=logercp.config('{a.profile}',deps); Merge_Joint_WorkUnits(c); Check_Joint_Results(c);"
with (logs/f'{a.profile}_merge.log').open('a') as f: subprocess.run(['matlab','-batch',cmd],cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
