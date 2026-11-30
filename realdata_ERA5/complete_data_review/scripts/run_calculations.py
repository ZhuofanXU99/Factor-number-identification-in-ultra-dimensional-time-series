from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
import subprocess,os,json,sys
ROOT=Path(__file__).resolve().parents[1]
def run(season):
 env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4')
 commands=[('fit',['/home/xuzf/Matlab/bin/matlab','-batch',f"addpath('scripts');fit_updated('{season}')"]),('forecast',[sys.executable,'scripts/score_updated.py',season])]
 for stage,cmd in commands:
  print('START',season,stage,flush=True)
  with (ROOT/f'logs/{season}_{stage}.log').open('w') as f:subprocess.run(cmd,cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
  print('DONE',season,stage,flush=True)
def main():
 (ROOT/'TASK_STATUS.json').write_text(json.dumps({'status':'RUNNING_UPDATED_MODELS','started_utc':datetime.now(timezone.utc).isoformat()},indent=2)+'\n')
 with ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(run,['MAM','JJA','SON','DJF']))
 (ROOT/'TASK_STATUS.json').write_text(json.dumps({'status':'MODELS_AND_FORECASTS_COMPLETE'},indent=2)+'\n')
 print('ALL_CALCULATIONS_COMPLETE',flush=True)
if __name__=='__main__':main()
