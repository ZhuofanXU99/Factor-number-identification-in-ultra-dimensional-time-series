"""Advance complete verified windows and keep reports current during long waits."""
from pathlib import Path
import csv
import fcntl
import hashlib
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone, timedelta

import pipeline_policy as policy

ROOT = Path(__file__).resolve().parents[1]
NAMES = ['PILOT720', 'MAM', 'JJA', 'SON', 'DJF']
RANGES = {'PILOT720':[('2025-04-01','2025-05-01')],
          'MAM':[('2025-04-01','2025-06-01'),('2026-03-01','2026-04-01')],
          'JJA':[('2025-06-01','2025-09-01')], 'SON':[('2025-09-01','2025-12-01')],
          'DJF':[('2025-12-01','2026-03-01')]}


def atomic(path, obj):
    temp = path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(obj,indent=2))
    os.replace(temp,path)


def load(path):
    return json.loads(path.read_text()) if path.exists() else {}


def needed(name):
    dates = set()
    for a,b in RANGES[name]:
        t = datetime.fromisoformat(a).replace(tzinfo=timezone.utc)
        stop = datetime.fromisoformat(b).replace(tzinfo=timezone.utc)
        while t < stop:
            dates.add(t.isoformat()); t += timedelta(hours=1)
    if name == 'PILOT720':
        end = datetime(2025,4,30,23,tzinfo=timezone.utc)
        dates |= {(end+timedelta(hours=h)).isoformat() for h in [6,24]}
    return dates


def update_coverage(state):
    current = set()
    path = ROOT/'data/available_time_index.csv'
    if path.exists():
        with path.open() as stream:
            current = {row['time'] for row in csv.DictReader(stream)}
    state['archive'] = load(ROOT/'data/DATA_MANIFEST.json').get('status','MISSING')
    state['archive_hours'] = len(current)
    for name in NAMES:
        stage = state['stages'].setdefault(name,{})
        wanted = needed(name)
        stage.update(available_hours=len(wanted & current),required_hours=len(wanted))
    return current


def publish(state):
    state['updated_utc'] = datetime.now(timezone.utc).isoformat()
    atomic(ROOT/'logs/pipeline_status.json',state)
    with (ROOT/'logs/report.log').open('a') as output:
        code = subprocess.run([sys.executable,'scripts/progress_summary.py'],cwd=ROOT,
                              stdout=output,stderr=subprocess.STDOUT).returncode
    return code


def matlab(expr, label, state):
    print('STAGE',label,flush=True)
    with (ROOT/'logs'/f'{label}.log').open('a') as output:
        process = subprocess.Popen(['/home/xuzf/Matlab/bin/matlab','-batch',expr],cwd=ROOT,
                      stdout=output,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL)
        state['active_process'] = {'pid':process.pid,'stage':label,'started_epoch':time.time()}
        publish(state)
        while True:
            try:
                code = process.wait(timeout=30)
                break
            except subprocess.TimeoutExpired:
                update_coverage(state)
                publish(state)
    state.pop('active_process',None)
    return code


def refresh_report():
    evidence = [ROOT/'data/available_time_index.csv',ROOT/'scripts/results_overview.py',
                ROOT/'scripts/report.py',ROOT/'scripts/render_report.py',ROOT/'scripts/seasonal_findings.py']
    evidence += list((ROOT/'results').glob('*/run_manifest.json'))
    signature = hashlib.sha256(json.dumps([(str(p),p.stat().st_mtime_ns,p.stat().st_size)
                              for p in evidence if p.exists()]).encode()).hexdigest()
    previous = load(ROOT/'logs/report_refresh.json')
    if previous.get('signature') == signature and previous.get('status') == 'COMPLETE':
        return 0
    codes = []
    with (ROOT/'logs/report.log').open('a') as output:
        for script in ['scripts/report.py','scripts/results_overview.py']:
            codes.append(subprocess.run([sys.executable,script],cwd=ROOT,
                         stdout=output,stderr=subprocess.STDOUT).returncode)
    atomic(ROOT/'logs/report_refresh.json',{'signature':signature,
        'status':'COMPLETE' if not any(codes) else 'FAILED','codes':codes,
        'updated_utc':datetime.now(timezone.utc).isoformat()})
    return 1 if any(codes) else 0


def main():
    with (ROOT/'logs/.pipeline.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        assert load(ROOT/'validation/selftest.json').get('status') == 'PASS'
        assert load(ROOT/'validation/integration_test.json').get('status') == 'PASS'
        previous = load(ROOT/'logs/pipeline_status.json')
        # Retry counters survive service restarts; COMPLETE manifests decide
        # whether a model should run, so HOPE NONCONVERGED is not a process error.
        state = {'status':'RUNNING','pid':os.getpid(),'stages':previous.get('stages',{}),
                 'errors':previous.get('errors',[]),'started_utc':datetime.now(timezone.utc).isoformat()}
        for name, stage in state['stages'].items():
            for kind, status in [('model','MODELING'),('calibration','FINALIZING_CALIBRATION')]:
                if stage.get('status') == status and stage.get(f'{kind}_attempts',0):
                    policy.finish(stage,kind,-15,False,time.time())
                    state['errors'].append(f'{name}: {kind} interrupted before service restart')
        atomic(ROOT/'logs/pipeline.pid.json',{'pid':os.getpid()})
        (ROOT/'logs/pipeline.pid').write_text(str(os.getpid())+'\n')
        while True:
            current = update_coverage(state)
            for name in NAMES:
                stage = state['stages'].setdefault(name,{})
                candidates = list((ROOT/'cache').glob(name+'_*'))
                if len(candidates) != 1:
                    stage['status'] = 'WAITING_CALIBRATION_SETUP'; continue
                cache = candidates[0]; expect = 298 if name == 'PILOT720' else 698
                stage['null_draws'] = len(list(cache.glob('draw_*.mat')))
                stage['expected_null_draws'] = expect
                if not (cache/'calibration.json').exists():
                    if stage['null_draws'] < expect:
                        stage['status'] = 'CALIBRATING'; continue
                    if not policy.can_attempt(stage,'calibration',time.time()):
                        continue
                    policy.begin(stage,'calibration'); publish(state)
                    code = matlab(f"addpath(pwd); c=eastasia.config(); eastasia.finalize_calibration(c,'{name}');",'finalize_'+name,state)
                    ok = load(cache/'calibration.json').get('status') == 'VERIFIED'
                    if not policy.finish(stage,'calibration',code,ok,time.time()):
                        state['errors'].append(f'{name}: calibration attempt {stage["calibration_attempts"]} failed')
                        continue
                stage['calibration'] = 'VERIFIED'
                if not needed(name) <= current:
                    stage['status'] = 'WAITING_DATA'; continue
                model = load(ROOT/'results'/name/'run_manifest.json')
                if model.get('status') == 'COMPLETE':
                    stage['status'] = 'COMPLETE'; continue
                if not policy.can_attempt(stage,'model',time.time()):
                    continue
                policy.begin(stage,'model'); publish(state)
                code = matlab(f"addpath(pwd); Run_EastAsia('{name}');",'model_'+name,state)
                ok = load(ROOT/'results'/name/'run_manifest.json').get('status') == 'COMPLETE'
                if not policy.finish(stage,'model',code,ok,time.time()):
                    state['errors'].append(f'{name}: model attempt {stage["model_attempts"]} failed')
                publish(state)
                refresh_report()
            current = update_coverage(state)
            all_models = all(state['stages'][name].get('status') == 'COMPLETE' for name in NAMES)
            unresolved = any(state['stages'][name].get('status','').startswith(('RETRY_','FAILED_')) for name in NAMES)
            state['status'] = 'PARTIAL_WITH_ERRORS' if unresolved else 'RUNNING'
            ready_to_finish = all_models and state['archive'] == 'VERIFIED'
            if ready_to_finish:
                state['status'] = 'FINALIZING_REPORTS'
            summary_code = publish(state)
            report_code = refresh_report()
            if ready_to_finish and summary_code == 0 and report_code == 0:
                state['status'] = 'COMPLETE'
                publish(state)
                break
            print('STATUS',len(current),'hours',{n:s.get('status') for n,s in state['stages'].items()},flush=True)
            time.sleep(60)


if __name__ == '__main__':
    main()
