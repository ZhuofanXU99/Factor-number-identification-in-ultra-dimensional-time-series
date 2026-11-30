#!/usr/bin/env python3
"""Independent MATLAB processes; exclusive work-unit files, original indices.

Rerun the same command to resume. A single coordinator may own each outputDir.
No Parallel Computing Toolbox is needed; every simulation executes in MATLAB.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]

def q(s):
    return "'" + str(s).replace("'", "''") + "'"

def matlab(expr, logfile):
    with logfile.open('w') as stream:
        p = subprocess.run(['matlab', '-batch', 'maxNumCompThreads(1);' + expr],
                           cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT)
    if p.returncode:
        raise RuntimeError(f'MATLAB exited {p.returncode}: {logfile}')

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('profile', choices=['paper', 'stress'])
    parser.add_argument('--workers', type=int, default=12)
    parser.add_argument('--tag', default='codex_v1')
    args = parser.parse_args()
    output = ROOT / 'results' / (args.profile + '_' + args.tag)
    logs = output / 'worker_logs'; logs.mkdir(parents=True, exist_ok=True)
    lock = output / 'coordinator.lock'
    # Kernel flock is released automatically if the coordinator crashes.
    import fcntl
    with lock.open('w') as lockstream:
        fcntl.flock(lockstream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        start = time.time()
        matlab(f'Prepare_LogER_Run({q(args.profile)},{q(output)});', logs / 'prepare.log')
        sizes = 4 if args.profile == 'paper' else 2
        cases = 3 if args.profile == 'paper' else 5
        reps = 100 if args.profile == 'paper' else 200
        methods = ['actual'] if args.profile == 'paper' else ['actual', 'goe_independent']
        for phase in ['calibration', 'data']:
            tasks = []
            for s in range(sizes, 0, -1):
                if phase == 'calibration':
                    jobs = [(0, method, first, min(first + 49, 999))
                            for method in methods for first in range(1, 1000, 50)]
                else:
                    jobs = [(c, 'all', first, min(first + 24, reps))
                            for c in range(1, cases + 1) for first in range(1, reps + 1, 25)]
                for c, method, first, last in jobs:
                    label = f'{phase}_s{s}_c{c}_{method}_{first:04d}_{last:04d}'
                    expr = f'Run_LogER_WorkUnit({q(output)},{q(phase)},{s},{c},{first},{last},{q(method)});'
                    tasks.append((expr, logs / (label + '.log')))
            with ThreadPoolExecutor(max_workers=args.workers) as pool:
                futures = {pool.submit(matlab, *task): task[1].stem for task in tasks}
                for i, future in enumerate(as_completed(futures), 1):
                    future.result()
                    print(f'{args.profile} {phase}: {i}/{len(tasks)} units complete ({futures[future]})', flush=True)
            matlab(f'Merge_LogER_WorkUnits({q(output)},{q(phase)});', logs / (phase + '_merge.log'))
        matlab(f"S=load(fullfile({q(output)},'configuration.mat')); loger.run_experiment(S.bundle.cfg);",
               logs / 'finalize.log')
        report = {'status': 'COMPLETE', 'profile': args.profile, 'workers': args.workers,
                  'startedUnix': start, 'finishedUnix': time.time(), 'wallSeconds': time.time() - start,
                  'global_indices_preserved': True, 'threads_per_matlab': 1}
        (output / f'EXECUTION_{int(start)}.json').write_text(json.dumps(report, indent=2))
        print(json.dumps(report), flush=True)

if __name__ == '__main__':
    main()
