from pathlib import Path
import time,subprocess,json
root=Path(__file__).resolve().parent;out=root/'results/er_vs_loger_alpha';start=time.time()
while len(list((out/'actual_extra').glob('job_?????.mat')))<3600:
 time.sleep(10)
commands=[['/home/xuzf/Matlab/bin/matlab','-singleCompThread','-batch','Run_V6_Collect(true)'],['python3','analyze_results.py'],['python3','export_artifacts.py'],['python3','build_report.py'],['python3','export_artifacts.py']]
for i,cmd in enumerate(commands):
 print('Starting',cmd,flush=True)
 log=root/'validation'/f'final_step_{i+1}.log'
 with log.open('w') as f:r=subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT)
 if r.returncode:
  print('FAILED',i+1,log,flush=True);raise SystemExit(r.returncode)
 print('Completed',i+1,flush=True)
(root/'validation/finalization_completed.json').write_text(json.dumps({'complete':True,'secondsIncludingWait':time.time()-start,'commands':commands},indent=2))
print('Final PDF and all result layers complete',flush=True)
