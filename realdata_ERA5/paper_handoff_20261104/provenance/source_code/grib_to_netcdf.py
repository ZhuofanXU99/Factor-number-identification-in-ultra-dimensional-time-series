#!/usr/bin/env python3
"""Field-wise GRIB conversion. Disk axes reverse to MATLAB [lat,lon,p,time].
Every input is audited; existing output must match its source SHA256. PILOT
lives separately and never creates duplicate archive hours.
"""
import argparse,csv,json,os,sys,fcntl,time
from pathlib import Path
import numpy as np
import netCDF4 as nc
import eccodes as ec
from era5_io import *
def convert(path,out,resume):
 req=json.loads(path.with_suffix('.request.json').read_text());target=out/(path.stem+'.nc');meta=target.with_suffix('.audit.json')
 if resume and target.exists() and meta.exists():
  old=json.loads(meta.read_text());assert old['status']=='verified','unverified output'
  assert old['source_sha256']==sha256(path),'source changed';assert old['output_sha256']==sha256(target),'output corrupted'
  assert old['times']==[t.isoformat() for t in timestamps(req)],'request changed'
  return old
 audit=audit_grib(path,req)
 ts=timestamps(req);lookup={t.strftime('%Y%m%d%H%M'):i for i,t in enumerate(ts)};partial=target.with_suffix('.nc.partial')
 # A killed conversion may leave a truncated HDF5 file. Restart that block
 # from scratch; partial files are never valid resumable NetCDF outputs.
 if partial.exists(): partial.unlink()
 with nc.Dataset(partial,'w',format='NETCDF4') as ds:
  for k,z in [('time',len(ts)),('pressure',12),('longitude',281),('latitude',161)]:ds.createDimension(k,z)
  for name,values,units in [('latitude',np.arange(15,55.001,.25),'degrees_north'),('longitude',np.arange(70,140.001,.25),'degrees_east'),('pressure',LEVELS,'hPa')]:v=ds.createVariable(name,'f8',(name,));v[:]=values;v.units=units
  v=ds.createVariable('time','i8',('time',));v.units='hours since 1970-01-01 00:00:00 UTC';v.calendar='standard';v[:]=[int(t.timestamp()/3600) for t in ts]
  temp=ds.createVariable('temperature','f4',('latitude','longitude','pressure','time'),zlib=True,complevel=1,chunksizes=(161,281,1,1));temp.units='K';temp.long_name='ERA5 pressure-level temperature';ds.source_sha256=audit['sha256'];ds.expver='1';ds.canonical_order='latitude,longitude,pressure,time';ds.Conventions='CF-1.8'
  sentinels=[]
  for g in grib_fields(path):
   stamp=f"{int(ec.codes_get(g,'validityDate')):08}{int(ec.codes_get(g,'validityTime')):04}";ti=lookup[stamp];pi=LEVELS.index(int(ec.codes_get(g,'level')))
   lat=ec.codes_get_array(g,'latitudes');lon=(ec.codes_get_array(g,'longitudes')+180)%360-180;li=np.rint((lat-15)*4).astype(int);lj=np.rint((lon-70)*4).astype(int);values=ec.codes_get_values(g);z=np.empty((281,161),np.float32);z[lj,li]=values;temp[:,:,pi,ti]=z.T
   if ti in [0,len(ts)-1] and pi in [0,11]:sentinels.append(dict(time_index=ti+1,pressure_index=pi+1,latitude_index=7,longitude_index=13,value=float(z[12,6])))
  assert np.isfinite(temp[:]).all()
 os.replace(partial,target);audit.update(source_sha256=audit.pop('sha256'),output_sha256=sha256(target),file=str(target.resolve()),times=[t.isoformat() for t in ts],sentinels=sentinels,source=str(path.resolve()));atomic_json(meta,audit);return audit

def write_inventory(out,audits,pilot=False):
 """Expose incomplete coverage without pretending the full archive is ready."""
 rows=[dict(time=t,file=b['file'],file_index=i+1) for b in audits for i,t in enumerate(b['times'])];rows.sort(key=lambda r:r['time']);assert len({r['time'] for r in rows})==len(rows),'duplicate hours'
 expected_hours=24 if pilot else 9480
 expected_start=datetime(2025,4,1,tzinfo=timezone.utc)
 expected_stop=expected_start+timedelta(hours=expected_hours-1)
 times=[datetime.fromisoformat(r['time']) for r in rows]
 assert all(expected_start<=t<=expected_stop for t in times),'outside archive bounds'
 continuous=all(b-a==timedelta(hours=1) for a,b in zip(times,times[1:]))
 complete=len(rows)==expected_hours and continuous
 if rows:
  # Downloads arrive from disjoint queues. Gaps are expected until complete.
  # Production MATLAB still requires the complete time_index.csv.
  index_name='time_index.csv' if complete else 'available_time_index.csv'
  tmp=out/(index_name+'.partial')
  with tmp.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=['time','file','file_index']);w.writeheader();w.writerows(rows)
  os.replace(tmp,out/index_name)
 with (out/'data_manifest.csv.partial').open('w',newline='') as f:
  cols=['file','source','source_sha256','output_sha256','fields','hours','status'];w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore');w.writeheader();w.writerows(audits)
 os.replace(out/'data_manifest.csv.partial',out/'data_manifest.csv')
 atomic_json(out/'conversion_report.json',dict(blocks=len(audits),hours=len(rows),expected_hours=expected_hours,complete=complete,continuous=continuous,audits=audits))
 print(f'Archive: {len(rows)}/{expected_hours} hours; complete={complete}',flush=True)
 return complete

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--raw',default='data/raw');ap.add_argument('--out',default='data/processed');ap.add_argument('--resume',action='store_true');ap.add_argument('--pilot',action='store_true');ap.add_argument('--watch',action='store_true');a=ap.parse_args();raw=Path(a.raw);out=Path(a.out)
 if a.pilot:raw=raw/'pilot';out=out/'pilot'
 out.mkdir(parents=True,exist_ok=True)
 # Only one converter can own this output directory, including watch runs.
 with (out/'.conversion.lock').open('w') as lock:
  try: fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  except BlockingIOError: raise SystemExit('Another converter owns this output directory.')
  completed={}
  while True:
   for p in sorted(raw.glob('era5_t_*.grib')):
    if p in completed: continue
    try:
     completed[p]=convert(p,out,a.resume);print('CONVERTED',p.name,flush=True)
    except Exception as exc:
     print(f'FAILED {p.name}: {exc}',file=sys.stderr,flush=True);raise
   complete=write_inventory(out,list(completed.values()),a.pilot)
   if complete or not a.watch: break
   time.sleep(60)
if __name__=='__main__':main()
