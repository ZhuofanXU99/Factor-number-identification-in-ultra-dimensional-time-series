"""Continue only when the independently verified v4 completion marker exists."""
from pathlib import Path
import json,time,subprocess,sys,os
ROOT=Path(__file__).resolve().parents[1];V4=ROOT.parents[1]/'v4_realdata_ERA5';marker=V4/'data/MARCH_2025_COMPLETION.json'
def state(status,**kw):
    (ROOT/'TASK_STATUS.json').write_text(json.dumps(dict(status=status,**kw),ensure_ascii=False,indent=2)+'\n');print(status,flush=True)
env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4')
state('DOWNLOADING_MARCH_VIA_CDS')
if not marker.exists():
    with (V4/'logs/march2025_completion.log').open('a') as f:r=subprocess.run([sys.executable,str(V4/'scripts/complete_march2025.py')],cwd=V4,env=env,stdout=f,stderr=subprocess.STDOUT)
    if r.returncode:
        state('FAILED',stage='March download',returncode=r.returncode);raise SystemExit(r.returncode)
assert json.loads(marker.read_text())['status']=='COMPLETE'
for status,script in [('PREPARING_COMPLETE_DATA','prepare_data.py'),('RUNNING_FOUR_SEASON_WINDOWS','run_experiment.py'),('INDEPENDENT_VALIDATION','collect_check.py'),('BUILDING_REPORT','build_report.py')]:
    state(status)
    with (ROOT/'logs'/('pipeline_'+script+'.log')).open('w') as f:r=subprocess.run([sys.executable,str(ROOT/'scripts'/script)],cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT)
    if r.returncode:
        state('FAILED',stage=script,returncode=r.returncode);raise SystemExit(r.returncode)
state('REPORT_READY_FOR_VISUAL_REVIEW',download_status='COMPLETE',human_visual_review='pending')
render=ROOT/'validation/render';render.mkdir(exist_ok=True)
subprocess.run(['pdftoppm','-scale-to','650','-png',str(ROOT/'reports/ERA5_完整春季_四季24h训练窗回测.pdf'),str(render/'page')],check=True)
with (ROOT/'logs/pipeline_verify_delivery.log').open('w') as f:r=subprocess.run([sys.executable,str(ROOT/'scripts/verify_delivery.py')],cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT)
if r.returncode:
    state('FAILED',stage='delivery verification',returncode=r.returncode);raise SystemExit(r.returncode)
print('REPORT_AND_PACKAGE_READY; visual review pending',flush=True)
