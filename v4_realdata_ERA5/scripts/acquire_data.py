"""Acquire and verify the authorized East Asia archive with resumable workers."""
import argparse
import concurrent.futures
import csv
import fcntl
import json
import logging
import os
import time
from datetime import date, datetime, timezone, timedelta
from pathlib import Path
import cdsapi
import download_era5 as downloader
import convert_era5 as converter
from era5_io import blocks, tag, atomic_json, sha256

ROOT=Path(__file__).resolve().parents[1]
logging.getLogger('ecmwf').setLevel(logging.ERROR)
logging.getLogger('cads_api_client').setLevel(logging.ERROR)
logging.getLogger('multiurl').setLevel(logging.ERROR)

def jobs():
    # The first day is an independent semantic probe; no duplicated hours.
    yield 2025,4,[1]
    yield 2025,4,list(range(2,8))
    for y,m,days in blocks():
        if y==2025 and m==4 and days[0]==1:continue
        yield y,m,days

def one(job):
    y,m,days=job;key=tag(y,m,days)
    client=cdsapi.Client(quiet=True,progress=False)
    raw=ROOT/'data/raw';out=ROOT/'data/processed'
    for attempt in range(6):
        try:
            print(f'REQUEST {key} attempt={attempt+1}',flush=True)
            downloader.run_block(client,raw,y,m,days,True,3)
            audit=converter.convert(raw/f'era5_t_{key}.grib',out,True)
            print(f'READY {key} hours={audit["hours"]}',flush=True)
            return audit
        except Exception as exc:
            msg=str(exc)
            # Never emit tokens or authenticated download URLs.
            auth=any(s in msg for s in ('licence_required','required licences not accepted','401','403'))
            atomic_json(ROOT/'logs'/f'acquire_{key}_error.json',{'tag':key,'exception_type':type(exc).__name__,'authorization_failure':auth,'attempt':attempt+1})
            print(f'ERROR {key} type={type(exc).__name__} authorization_failure={auth}',flush=True)
            if auth or attempt==5:raise RuntimeError(f'{key}: {type(exc).__name__}; authorization_failure={auth}') from None
            time.sleep(min(30,2**(attempt+1)))

def inventory():
    audits=[]
    for p in sorted((ROOT/'data/processed').glob('*.audit.json')):
        a=json.loads(p.read_text())
        if a.get('status')=='verified':audits.append(a)
    rows=sorted([{'time':t,'file':a['file'],'file_index':i+1} for a in audits for i,t in enumerate(a['times'])],key=lambda r:r['time'])
    assert len({r['time'] for r in rows})==len(rows)
    expected=395*24
    target=ROOT/'data/available_time_index.csv'
    tmp=target.with_suffix('.csv.partial')
    with tmp.open('w') as f:
        w=csv.DictWriter(f,fieldnames=['time','file','file_index']);w.writeheader();w.writerows(rows)
    os.replace(tmp,target)
    complete=len(rows)==expected
    if complete:
        times=[datetime.fromisoformat(r['time']) for r in rows]
        assert times[0]==datetime(2025,4,1,tzinfo=timezone.utc)
        assert times[-1]==datetime(2026,4,30,23,tzinfo=timezone.utc)
        assert all(b-a==timedelta(hours=1) for a,b in zip(times,times[1:]))
        final=ROOT/'data/time_index.csv';final.write_bytes(target.read_bytes())
    atomic_json(ROOT/'data/DATA_MANIFEST.json',{'status':'VERIFIED' if complete else 'PARTIAL','hours':len(rows),'expected_hours':expected,'blocks':len(audits),'area_N_W_S_E':[55,70,15,140],'dims':[161,281,12],'index_sha256':sha256(target),'files':audits})
    print(f'INVENTORY {len(rows)}/{expected} hours',flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=1);a=ap.parse_args()
    with (ROOT/'data/.acquire.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        queue=list(jobs())
        # Persist existing jobs before submitting anything, including requests
        # whose earlier local process ended while CDS was still working.
        client=cdsapi.Client(quiet=True,progress=False).client
        planned={tag(*j):downloader.request_for(*j) for j in queue}
        for job in client.get_jobs(limit=100,sortby='-created',status=['accepted','running','successful']).json['jobs']:
            if job.get('created','')<'2026-10-22':continue
            remote=client.get_remote(job['jobID']);req=remote.request
            for key,expected in planned.items():
                if req==expected:
                    atomic_json(ROOT/'data/raw'/f'era5_t_{key}.remote.json',{'request_id':job['jobID'],'tag':key})
                    print(f'RESUME_REMOTE {key} status={job["status"]}',flush=True)
        a.workers=1
        atomic_json(ROOT/'data/download_plan.json',[{'tag':tag(*j),'year':j[0],'month':j[1],'days':j[2]} for j in queue])
        one(queue[0]);inventory()
        errors=[]
        for job in queue[1:]:
            try: one(job)
            except Exception as exc: errors.append(str(exc))
            inventory()
        atomic_json(ROOT/'logs/acquisition_status.json',{'status':'FAILED' if errors else 'COMPLETE','errors':errors})
        if errors:raise SystemExit(2)

if __name__=='__main__':main()
