#!/usr/bin/env python3
"""Attach to this launch, fill three exclusive MATLAB slots, finish both designs.
Only --attach uses existing PIDs. Otherwise use run_all_remaining.py to resume.
"""
import argparse,subprocess,time,pathlib,json,os
p=argparse.ArgumentParser();p.add_argument('--pilot',type=int,required=True);p.add_argument('--positive-pilot',type=int,required=True);p.add_argument('--worker1',type=int,required=True);a=p.parse_args()
root=pathlib.Path(__file__).resolve().parents[1];logs=root/'validation/native';statefile=logs/'BACKGROUND_STATUS.json';children=[]
state={'managerPID':os.getpid(),'status':'RUNNING','started':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'processes':{},'phases':[]}
def alive(pid):
 try:
  stat=pathlib.Path(f'/proc/{pid}/stat').read_text();return stat.split(') ')[1].split()[0]!='Z'
 except FileNotFoundError:return False
def save():statefile.write_text(json.dumps(state,indent=2)+'\n')
def launch(name,body):
 f=(logs/(name+'.log')).open('a');pr=subprocess.Popen(['matlab','-batch','maxNumCompThreads(16); '+body],cwd=root,stdout=f,stderr=subprocess.STDOUT,start_new_session=True)
 children.append((pr,f));state['processes'][name]=pr.pid;save();return pr
def waitpid(pid):
 while alive(pid):time.sleep(10)
def run(name,body):
 pr=launch(name,body);rc=pr.wait();assert rc==0,(name,rc)
def verify_jobs(folder,ids):
 for j in ids:assert (root/folder/'jobs'/f'uhd_s2_rep{j:04d}.mat').exists(),(folder,j)
def refresh():
 subprocess.run(['python3','scripts/update_report.py'],cwd=root,check=True)
 subprocess.run(['python3','scripts/render_docs.py','docs/JOINT_EXPERIMENT_REPORT_ZH.md','docs/loger_cp_joint_manual_zh.md'],cwd=root,check=True)
 subprocess.run(['python3','scripts/snapshot_sources.py'],cwd=root,check=True)
try:
 state['processes'].update(pilot=a.pilot,positivePilot=a.positive_pilot,uhd_worker_1=a.worker1);save()
 waitpid(a.pilot);verify_jobs('results/uhd',[1,2]);state['phases'].append('original pilot finished');save()
 w2=launch('uhd_worker_2',"Run_Joint_WorkUnit('uhd',2,3,3);")
 run('uhd_pilot_export',"deps=Setup_LogER_CP(); c=logercp.config('uhd',deps); Collect_Joint(c);")
 waitpid(a.positive_pilot);verify_jobs('results/uhd_positive_ar',[1,2]);state['phases'].append('positive pilot finished');save()
 w3=launch('uhd_worker_3',"Run_Joint_WorkUnit('uhd',3,3,3);")
 run('positive_pilot_export',"addpath('scripts'); c=supplement_config(); Collect_Joint(c); label_supplement_figures(c.outputDir);")
 refresh()
 waitpid(a.worker1);assert w2.wait()==0;assert w3.wait()==0
 for u in range(1,4):verify_jobs(f'results/uhd/work_units/unit_{u:03d}',range(3+u-1,101,3))
 run('uhd_final_merge',"deps=Setup_LogER_CP(); c=logercp.config('uhd',deps); Merge_Joint_WorkUnits(c); Check_Joint_Results(c);")
 subprocess.run(['python3','scripts/audit_outputs.py','results/uhd'],cwd=root,check=True);state['phases'].append('original P1 COMPLETE');save();refresh()
 ps=[launch(f'positive_worker_{u}',f"addpath('scripts'); run_supplement_unit({u},3,3);") for u in range(1,4)]
 for pr in ps:assert pr.wait()==0
 run('positive_final_merge',"addpath('scripts'); c=supplement_config(); Merge_Joint_WorkUnits(c); Check_Joint_Results(c); label_supplement_figures(c.outputDir);")
 subprocess.run(['python3','scripts/audit_outputs.py','results/han','results/uhd','results/uhd_positive_ar'],cwd=root,check=True)
 run('final_artifact_check',"run('scripts/verify_artifacts.m'); run('scripts/baseline_source_unchanged.m');")
 state['phases'].append('positive supplement COMPLETE');state['status']='COMPLETE';save();refresh()
 subprocess.run(['python3','scripts/package_delivery.py'],cwd=root,check=True)
except Exception as e:
 state['status']='FAILED';state['error']=repr(e);save();raise
finally:
 for pr,f in children:f.close()
