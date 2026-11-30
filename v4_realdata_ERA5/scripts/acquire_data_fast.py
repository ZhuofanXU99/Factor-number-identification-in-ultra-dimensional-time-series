#!/usr/bin/env python3
"""Resume existing CDS requests, batch untouched dates by month, and overlap waits.

Each worker owns one complete request/download/audit/conversion sequence in a
separate process (netCDF/HDF5 is not safe to use from concurrent threads).
Only the parent publishes the canonical inventory. CDS quota errors back off;
valid request IDs and completed blocks are retained across restarts.
"""
import argparse
import calendar
import concurrent.futures
import fcntl
import json
import logging
import multiprocessing
import os
import time
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

import cdsapi
import acquire_data
import convert_era5 as converter
import download_era5 as downloader
from era5_io import DATASET, START, STOP, atomic_json, request_for, tag, sha256

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / 'data/raw'
OUT = ROOT / 'data/processed'


def now():
    return datetime.now(timezone.utc).isoformat()


def client():
    # Bound HTTP retries; the outer worker owns durable, visible retries.
    return cdsapi.Client(quiet=True, progress=False, timeout=60, retry_max=3,
                         sleep_max=30)


def parse_request(req):
    """Accept only the exact authorized field/grid and a contiguous date block."""
    y, m = int(req['year'][0]), int(req['month'][0])
    days = [int(d) for d in req['day']]
    assert days == list(range(days[0], days[-1] + 1)), 'non-contiguous request'
    assert req == request_for(y, m, days), 'request differs from authorized fields'
    assert START <= date(y, m, days[0]) <= date(y, m, days[-1]) <= STOP
    return y, m, days


def build_plan(raw=RAW):
    """Preserve every submitted/on-disk block and batch uncovered days by month."""
    preserved = {}
    for path in sorted(raw.glob('era5_t_*.request.json')):
        key = path.name.removeprefix('era5_t_').removesuffix('.request.json')
        if not ((raw / f'era5_t_{key}.remote.json').exists() or
                (raw / f'era5_t_{key}.grib').exists()):
            continue
        job = parse_request(json.loads(path.read_text()))
        assert tag(*job) == key, 'request filename does not match dates'
        preserved[key] = job
    used = set()
    for key, (y, m, days) in preserved.items():
        dates = {date(y, m, d) for d in days}
        assert not dates & used, f'overlapping existing request: {key}'
        used |= dates
    jobs = list(preserved.values())
    y, m = START.year, START.month
    while (y, m) <= (STOP.year, STOP.month):
        run = []
        for d in range(1, calendar.monthrange(y, m)[1] + 2):
            wanted = (d <= calendar.monthrange(y, m)[1] and
                      START <= date(y, m, d) <= STOP and date(y, m, d) not in used)
            if wanted:
                run.append(d)
            elif run:
                jobs.append((y, m, run))
                run = []
        y, m = (y + 1, 1) if m == 12 else (y, m + 1)
    # March closes MAM with the already downloaded Apr/May; then complete JJA,
    # SON, DJF and lastly the independent April holdout.
    jobs.sort(key=lambda j: (0 if j[:2] == (2026, 3) else 1, j[0], j[1], j[2][0]))
    dates = [date(y, m, d) for y, m, ds in jobs for d in ds]
    expected = {START + timedelta(days=i) for i in range((STOP - START).days + 1)}
    assert len(dates) == len(set(dates)) and set(dates) == expected
    return jobs


def recover_remote_requests(c):
    """Recover a submission whose process died before persisting its ID."""
    known = {json.loads(p.read_text())['request_id'] for p in RAW.glob('*.remote.json')}
    jobs = c.client.get_jobs(limit=100, sortby='-created',
                             status=['accepted', 'running', 'successful']).json['jobs']
    for item in jobs:
        if item.get('created', '') < '2026-10-22' or item['jobID'] in known:
            continue
        if item.get('processID') != DATASET:
            continue
        req = c.client.get_remote(item['jobID']).request
        try:
            job = parse_request(req)
        except (AssertionError, KeyError, ValueError, IndexError):
            continue
        key = tag(*job)
        state = RAW / f'era5_t_{key}.remote.json'
        if state.exists():
            continue
        atomic_json(RAW / f'era5_t_{key}.request.json', req)
        atomic_json(state, {'request_id': item['jobID'], 'tag': key})
        print(f'RECOVERED {key} status={item["status"]}', flush=True)


def ready(job):
    key = tag(*job)
    raw = RAW / f'era5_t_{key}.grib'
    nc = OUT / f'era5_t_{key}.nc'
    meta = OUT / f'era5_t_{key}.audit.json'
    if not (raw.exists() and nc.exists() and meta.exists()):
        return False
    audit = json.loads(meta.read_text())
    return (audit.get('status') == 'verified' and
            audit['source_sha256'] == sha256(raw) and
            audit['output_sha256'] == sha256(nc) and audit['hours'] == len(job[2]) * 24)


def worker(job):
    """Polling, quota waits and transient failures never consume a request ID."""
    for name in ['ecmwf', 'cads_api_client', 'multiurl']:
        logging.getLogger(name).setLevel(logging.ERROR)
    y, m, days = job
    key = tag(*job)
    req = request_for(*job)
    path = RAW / f'era5_t_{key}.remote.json'
    status_path = ROOT / 'logs' / f'fast_{key}.json'
    state = {'tag': key, 'hours': len(days) * 24, 'pid': os.getpid(),
             'started_utc': now(), 'failures': 0}

    def status(value, **extra):
        state.update(status=value, updated_utc=now(), **extra)
        atomic_json(status_path, state)

    atomic_json(RAW / f'era5_t_{key}.request.json', req)
    c = client()
    remote = None
    while True:
        try:
            if (RAW / f'era5_t_{key}.grib').exists():
                status('VERIFYING_LOCAL')
                downloader.run_block(c, RAW, y, m, days, True, 1)
            else:
                if remote is None:
                    if path.exists():
                        saved = json.loads(path.read_text())
                        remote = c.client.get_remote(saved['request_id'])
                        assert remote.request == req, 'remote request changed'
                    else:
                        queued = c.client.get_jobs(limit=100, status='accepted').json['jobs']
                        queued = [j for j in queued if j.get('processID') == DATASET]
                        if len(queued) >= 2:
                            status('WAITING_QUOTA')
                            time.sleep(60)
                            continue
                        status('SUBMITTING')
                        remote = c.client.submit(DATASET, req)
                        atomic_json(path, {'request_id': remote.request_id, 'tag': key})
                        print(f'SUBMITTED {key} request_id={remote.request_id}', flush=True)
                metadata = remote.json
                rs = metadata['status']
                status(rs.upper(), request_id=remote.request_id,
                       remote_created_utc=metadata.get('created'),
                       remote_started_utc=metadata.get('started'))
                if rs in ('failed', 'rejected', 'dismissed', 'deleted'):
                    # Keep the previous ID in status history before retrying.
                    state.setdefault('failed_request_ids', []).append(remote.request_id)
                    state['failed_request_ids'] = state['failed_request_ids'][-20:]
                    rejected = remote
                    path.unlink(missing_ok=True)
                    remote = None
                    # CDS can initially accept a job, then reject it for quota.
                    # Read the terminal reason so that quota waits do not count
                    # as data failures or exhaust the retry budget.
                    try:
                        rejected.get_results()
                    except Exception as reason:
                        # The service reports queue saturation as a 400 only
                        # after the job reaches rejected.  Preserve that
                        # distinction so backoff does not consume failures.
                        if 'maximum number queued' in str(reason).lower():
                            raise RuntimeError('queue_limit') from None
                        raise RuntimeError('remote_failed') from None
                    raise RuntimeError('remote_failed')
                if rs != 'successful':
                    time.sleep(30)
                    continue
                status('DOWNLOADING')
                downloader.run_block(c, RAW, y, m, days, True, 1)
            status('CONVERTING')
            audit = converter.convert(RAW / f'era5_t_{key}.grib', OUT, True)
            status('COMPLETE')
            print(f'READY {key} hours={audit["hours"]}', flush=True)
            return key
        except Exception as exc:
            msg = str(exc)
            quota = any(s in msg.lower() for s in ['maximum number queued', 'too many requests', '429', 'queue_limit'])
            response = getattr(exc, 'response', None)
            code = getattr(response, 'status_code', None)
            authorization = not quota and (code in (401, 403) or any(s in msg for s in ['licence_required', 'required licences not accepted']))
            state['failures'] += 0 if quota else 1
            status('WAITING_QUOTA' if quota else 'RETRYING',
                   exception_type=type(exc).__name__, authorization_failure=authorization)
            print(f'RETRY {key} type={type(exc).__name__} quota={quota} failures={state["failures"]}', flush=True)
            # Do not leak request URLs or credentials via exception tracebacks.
            if authorization or state['failures'] >= 12:
                status('FAILED')
                raise RuntimeError(f'{key}: {type(exc).__name__}; authorization_failure={authorization}') from None
            time.sleep(60 if quota else min(60, 5 * 2 ** min(state['failures'], 4)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=3)
    ap.add_argument('--plan-only', action='store_true')
    args = ap.parse_args()
    if args.workers < 1:
        ap.error('--workers must be positive')
    if args.plan_only:
        jobs = build_plan()
        print(json.dumps([{'tag': tag(*j), 'hours': 24 * len(j[2])} for j in jobs], indent=2))
        return
    with (ROOT / 'data/.acquire.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        recover_remote_requests(client())
        jobs = build_plan()
        atomic_json(ROOT / 'data/download_plan_fast.json', [
            {'tag': tag(*j), 'year': j[0], 'month': j[1], 'days': j[2]} for j in jobs])
        pending = [j for j in jobs if not ready(j)]
        # Every existing submitted block starts before any fresh submission.
        pending.sort(key=lambda j: not (RAW / f'era5_t_{tag(*j)}.remote.json').exists())
        state = {'status': 'RUNNING', 'pid': os.getpid(), 'workers': args.workers,
                 'started_utc': now(), 'total_blocks': len(jobs),
                 'remaining_blocks': len(pending), 'completed_blocks': len(jobs) - len(pending),
                 'controller': 'acquire_data_fast.py', 'errors': []}
        def publish():
            state['updated_utc'] = now()
            state['hours'] = json.loads((ROOT / 'data/DATA_MANIFEST.json').read_text())['hours']
            atomic_json(ROOT / 'logs/acquisition_status.json', state)
        acquire_data.inventory()
        publish()
        print(f'START workers={args.workers} pending={len(pending)} blocks={len(jobs)}', flush=True)
        # Spawn keeps the lock owned only by this parent, and isolates HDF5.
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers,
                mp_context=multiprocessing.get_context('spawn')) as pool:
            futures = {pool.submit(worker, j): tag(*j) for j in pending}
            while futures:
                done, _ = concurrent.futures.wait(futures, timeout=30,
                    return_when=concurrent.futures.FIRST_COMPLETED)
                for future in done:
                    key = futures.pop(future)
                    try:
                        future.result()
                        state['completed_blocks'] += 1
                    except Exception as exc:
                        state['errors'].append({'tag': key, 'type': type(exc).__name__})
                    state['remaining_blocks'] -= 1
                if done:
                    acquire_data.inventory()
                publish()
        acquire_data.inventory()
        archive = json.loads((ROOT / 'data/DATA_MANIFEST.json').read_text())
        state['status'] = 'COMPLETE' if archive['status'] == 'VERIFIED' else 'FAILED'
        publish()
        if state['status'] != 'COMPLETE':
            raise SystemExit(2)


if __name__ == '__main__':
    main()
