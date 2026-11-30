#!/usr/bin/env python3
"""Single-worker CDS requests with semantic audit, atomic checkpoints and resume.
403 licence failures stop immediately. Credentials are read only by cdsapi.
"""
import argparse,json,os,sys,time
from datetime import date,datetime,timezone
from pathlib import Path
from era5_io import *
from range_download import download_result
month_blocks=blocks

def run_block(client,out,y,m,days,resume,retries):
 key=tag(y,m,days);req=request_for(y,m,days);rq=out/f'era5_t_{key}.request.json';atomic_json(rq,req)
 target=out/f'era5_t_{key}.grib';partial=out/f'era5_t_{key}.grib.partial';meta=out/f'era5_t_{key}.audit.json'
 if resume and target.exists():
  if meta.exists():
   saved=json.loads(meta.read_text())
   if saved.get('status')=='verified' and saved.get('sha256')==sha256(target) and saved.get('hours')==len(timestamps(req)):
    return saved
  audit=audit_grib(target,req);audit['tag']=key;atomic_json(meta,audit);return audit
 for attempt in range(retries):
  try:
   # The CDS downloader may leave a truncated file when a connection drops.
   # Discard only the unverified assembled file; range_download retains
   # separately checksummed segments in .partial.parts for safe resume.
   if partial.exists():
    partial.unlink()
   state=out/f'era5_t_{key}.remote.json'
   remote=None
   if state.exists():
    saved=json.loads(state.read_text())
    remote=client.client.get_remote(saved['request_id'])
    if remote.status in ('failed','rejected','dismissed'):
     remote=None
   if remote is None:
    remote=client.client.submit(DATASET,req)
    atomic_json(state,{'request_id':remote.request_id,'tag':key})
   print(f'CDS_WAIT {key} status={remote.status}',flush=True)
   result=remote.get_results()
   download_result(result,partial)
   audit=audit_grib(partial,req);os.replace(partial,target);audit.update(tag=key,request=str(rq),target=str(target));atomic_json(meta,audit);print(f'VERIFIED {key}: {audit["fields"]} fields',flush=True);return audit
  except Exception as e:
   status='licence_required' if 'required licences not accepted' in str(e) else 'download_error'
   # The error body contains no configuration/key; never log client repr.
   audit=dict(tag=key,status=status,error_type=type(e).__name__,error_reason=('queue_limit' if 'Maximum number queued' in str(e) else 'request_or_download_error'),attempt=attempt+1,utc=datetime.now(timezone.utc).isoformat());atomic_json(meta,audit)
   if partial.exists():
    try: partial.unlink()
    except OSError: pass
   if status=='licence_required' or '401' in str(e) or '403' in str(e):raise RuntimeError(f'{status}: {e}') from None
   if attempt+1==retries:raise
   time.sleep(60 if 'Maximum number queued' in str(e) else min(60,2**(attempt+1)))
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--phase',choices=['pilot','development','all'],default='pilot');ap.add_argument('--outdir',default='data/raw');ap.add_argument('--resume',action='store_true');ap.add_argument('--plan',action='store_true');ap.add_argument('--retries',type=int,default=4);a=ap.parse_args();out=Path(a.outdir).resolve();out.mkdir(parents=True,exist_ok=True)
 jobs=list(blocks(stop=date(2025,4,30) if a.phase=='development' else STOP));
 if a.phase=='pilot':jobs=[(2025,4,[1])];out=out/'pilot';out.mkdir(exist_ok=True)
 planned=[dict(tag=tag(y,m,ds),request=request_for(y,m,ds),status='planned') for y,m,ds in jobs];atomic_json(out/'request_plan.json',planned)
 if a.plan:print(json.dumps(dict(blocks=len(jobs),hours=sum(len(z[2])*24 for z in jobs),phase=a.phase)));return 0
 import cdsapi
 client=cdsapi.Client(quiet=True,progress=False)
 if a.phase!='pilot':
  pilot=out/'pilot'/'era5_t_20250401_01.grib';assert pilot.exists(),'Run --phase pilot first';audit_grib(pilot,request_for(2025,4,[1]))
 try:
  for y,m,ds in jobs:run_block(client,out,y,m,ds,a.resume,a.retries)
 except Exception as e:print(str(e),file=sys.stderr);return 2
 return 0
if __name__=='__main__':raise SystemExit(main())
