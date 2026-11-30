#!/usr/bin/env python3
"""Resume both exact 100-draw designs, three exclusive workers, then audit/export."""
import subprocess,pathlib,time,json,argparse
p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=3);p.add_argument('--threads',type=int,default=16)
p.add_argument('--first-job',type=int,default=3);p.add_argument('--design',choices=['both','uhd','positive'],default='both');a=p.parse_args()
root=pathlib.Path(__file__).resolve().parents[1];logs=root/'validation/native'; report={}
for design in (['uhd','positive'] if a.design=='both' else [a.design]):
    start=time.time();jobs=[]
    for u in range(1,a.workers+1):
        body=(f"Run_Joint_WorkUnit('uhd',{u},{a.workers},{a.first_job});" if design=='uhd' else
              f"addpath('scripts'); run_supplement_unit({u},{a.workers},{a.first_job});")
        f=(logs/f'{design}_worker_{u}.log').open('a')
        pr=subprocess.Popen(['matlab','-batch',f'maxNumCompThreads({a.threads}); '+body],cwd=root,stdout=f,stderr=subprocess.STDOUT)
        jobs.append((pr,f));print(design,u,pr.pid,flush=True)
    codes=[]
    for pr,f in jobs:codes.append(pr.wait());f.close()
    report[design]={'seconds':time.time()-start,'returncodes':codes}
    (logs/'remaining_run.json').write_text(json.dumps(report,indent=2))
    if any(codes):raise SystemExit('Saved jobs retained. Inspect worker logs.')
    cfg="deps=Setup_LogER_CP(); c=logercp.config('uhd',deps);" if design=='uhd' else "addpath('scripts'); c=supplement_config();"
    with (logs/f'{design}_merge.log').open('a') as f:
        subprocess.run(['matlab','-batch',f'maxNumCompThreads({a.threads}); '+cfg+' Merge_Joint_WorkUnits(c); Check_Joint_Results(c);'+(" label_supplement_figures(c.outputDir);" if design=='positive' else '')],cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
    folder='uhd' if design=='uhd' else 'uhd_positive_ar'
    subprocess.run(['python3','scripts/audit_outputs.py','results/'+folder],cwd=root,check=True)

subprocess.run(['python3','scripts/update_report.py'],cwd=root,check=True)
subprocess.run(['python3','scripts/render_docs.py','docs/JOINT_EXPERIMENT_REPORT_ZH.md','docs/loger_cp_joint_manual_zh.md'],cwd=root,check=True)
subprocess.run(['python3','scripts/snapshot_sources.py'],cwd=root,check=True)
