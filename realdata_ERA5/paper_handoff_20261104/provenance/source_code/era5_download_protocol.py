"""Credential-free protocol helpers and strict ECMWF GRIB semantic audit."""
import calendar, hashlib, json, os
from datetime import date, datetime, timedelta, timezone
from pathlib import Path
LEVELS=[100,125,150,175,200,225,250,300,350,400,450,500]
DATASET='reanalysis-era5-pressure-levels'
START=date(2025,4,1); STOP=date(2026,4,30)
def blocks(start=START,stop=STOP):
 y,m=start.year,start.month
 while (y,m)<=(stop.year,stop.month):
  for a in range(1,calendar.monthrange(y,m)[1]+1,7):
   days=[d for d in range(a,min(a+6,calendar.monthrange(y,m)[1])+1) if start<=date(y,m,d)<=stop]
   if days: yield y,m,days
  y,m=(y+1,1) if m==12 else (y,m+1)
def request_for(y,m,days):
 return dict(product_type=['reanalysis'],variable=['temperature'],pressure_level=list(map(str,LEVELS)),year=[str(y)],month=[f'{m:02}'],day=[f'{d:02}' for d in days],time=[f'{h:02}:00' for h in range(24)],area=[55,70,15,140],data_format='grib',download_format='unarchived')
def tag(y,m,days): return f'{y:04}{m:02}{days[0]:02}_{days[-1]:02}'
def sha256(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''): h.update(b)
 return h.hexdigest()
def atomic_json(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True); tmp=p.with_suffix(p.suffix+'.partial')
 tmp.write_text(json.dumps(x,indent=2,sort_keys=True)+'\n');os.replace(tmp,p)
def timestamps(req):
 return [datetime(int(y),int(m),int(d),int(h[:2]),tzinfo=timezone.utc) for y in req['year'] for m in req['month'] for d in req['day'] for h in req['time']]
def grib_fields(path):
 import eccodes as ec
 with open(path,'rb') as f:
  while True:
   g=ec.codes_grib_new_from_file(f)
   if g is None: break
   try: yield g
   finally: ec.codes_release(g)
def audit_grib(path,req,check_values=True):
 import eccodes as ec
 import numpy as np
 expected={(t.isoformat(),p) for t in timestamps(req) for p in LEVELS}; seen=set(); versions=set(); count=0; low=float('inf'); high=-low
 for g in grib_fields(path):
  get=lambda k:ec.codes_get(g,k)
  assert get('shortName')=='t' and get('units')=='K','wrong variable/units'
  assert get('typeOfLevel')=='isobaricInhPa','wrong pressure axis'
  t=datetime.strptime(f"{int(get('validityDate')):08}{int(get('validityTime')):04}",'%Y%m%d%H%M').replace(tzinfo=timezone.utc)
  key=(t.isoformat(),int(get('level')));assert key in expected,f'unexpected {key}';assert key not in seen,f'duplicate {key}';seen.add(key)
  version=str(get('expver')).strip();versions.add(version);assert int(version)==1,f'Unapproved expver={version}; require final ERA5'
  assert get('Ni')==281 and get('Nj')==161,'grid size'; assert abs(get('iDirectionIncrementInDegrees')-.25)<1e-7 and abs(get('jDirectionIncrementInDegrees')-.25)<1e-7,'grid increment'
  lats=ec.codes_get_array(g,'latitudes');lons=(ec.codes_get_array(g,'longitudes')+180)%360-180
  assert np.allclose(np.unique(lats),np.arange(15,55.001,.25)) and np.allclose(np.unique(lons),np.arange(70,140.001,.25)),'ROI coordinates'
  if check_values:
   z=ec.codes_get_values(g);assert int(get('numberOfMissing'))==0 and np.isfinite(z).all(),'missing temperature';low=min(low,float(z.min()));high=max(high,float(z.max()))
  count+=1
 assert seen==expected,f'fields={count}, expected={len(expected)}'
 return dict(status='verified',fields=count,hours=len(timestamps(req)),expver=sorted(versions),units='K',grid=[161,281,12],temperature_min=low,temperature_max=high,sha256=sha256(path),bytes=Path(path).stat().st_size,verified_utc=datetime.now(timezone.utc).isoformat())
