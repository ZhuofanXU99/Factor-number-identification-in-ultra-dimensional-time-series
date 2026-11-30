#!/usr/bin/env python3
"""Kill real MATLAB processes only after an incomplete checkpoint is visible."""
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import time
import numpy as np
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / 'validation/audits/resume'

def quote(s):
    return "'" + str(s).replace("'", "''") + "'"

def start(mode, folder, reference=None, cwd=ROOT, label=None):
    expr = f"Run_Resume_Audit({quote(mode)},{quote(folder)}"
    if reference is not None:
        expr += ',' + quote(reference)
    expr += ')'
    log = AUDIT / ((label or (folder.name + '_' + mode)) + '.log')
    stream = log.open('w')
    proc = subprocess.Popen(['matlab', '-batch', expr], cwd=cwd,
                            stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
    return proc, stream

def finish(proc, stream):
    code = proc.wait(); stream.close()
    assert code == 0, f'MATLAB audit exited {code}'

def main():
    AUDIT.mkdir(parents=True, exist_ok=False)
    baseline = AUDIT / 'baseline'
    finish(*start('run', baseline))
    report = {'status': 'RUNNING', 'interruptions': []}
    for stage in ['calibration', 'data']:
        folder = AUDIT / stage
        proc, stream = start('run', folder, label=stage + '_killed')
        target = folder / ('calibration_actual_s1.mat' if stage == 'calibration' else 'data_c1_s1.mat')
        deadline = time.monotonic() + 180
        while True:
            assert proc.poll() is None, 'Process completed before interruption'
            assert time.monotonic() < deadline, 'No incomplete checkpoint appeared'
            if target.exists():
                b = loadmat(target, simplify_cells=True)['bundle']
                done = np.isfinite(b['M']) if stage == 'calibration' else np.asarray(b['done'], dtype=bool)
                n = int(np.sum(done))
                if 2 <= n < len(done):
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait(); stream.close()
                    shutil.copy2(target, AUDIT / (stage + '_interrupted_checkpoint.mat'))
                    b = loadmat(target, simplify_cells=True)['bundle']
                    done = np.isfinite(b['M']) if stage == 'calibration' else np.asarray(b['done'], dtype=bool)
                    saved = int(np.sum(done))
                    assert 0 < saved < len(done)
                    report['interruptions'].append({'stage': stage, 'saved': saved, 'budget': len(done), 'signal': 'SIGKILL'})
                    break
            time.sleep(.01)
        finish(*start('run', folder, label=stage + '_resumed'))
        finish(*start('compare', folder, baseline))
    finish(*start('conflicts', baseline))
    isolated = AUDIT / 'source_copy'; isolated.mkdir()
    for p in ROOT.glob('*.m'):
        shutil.copy2(p, isolated / p.name)
    shutil.copytree(ROOT / '+loger', isolated / '+loger')
    with (isolated / '+loger/options.m').open('a') as f:
        f.write('\n% Deliberate isolated source-signature conflict.\n')
    finish(*start('source_conflict', baseline, cwd=isolated))
    report['status'] = 'PASS'
    report['configuration_conflict'] = report['resume_false'] = report['source_conflict'] = 'PASS'
    (AUDIT / 'report.json').write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2), flush=True)

if __name__ == '__main__':
    main()
