"""Small synthetic fixture only; never part of ERA5 result tables."""
import numpy as np,netCDF4 as nc,hashlib,json,csv
from pathlib import Path
from datetime import datetime,timedelta,timezone
r=Path(__file__).resolve().parents[1]/'validation/integration_fixture'
for d in ['data/processed','validation','results','cache','logs']:(r/d).mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(18);dims=(8,9,12);n=744
A=[rng.normal(size=(d,2)) for d in dims];A=[a/np.linalg.norm(a,axis=0) for a in A]
V=np.einsum('ir,jr,kr->ijkr',*A).reshape((864,2),order='F')
f=np.zeros((2,n));f[:,0]=rng.normal(size=2)
for i in range(1,n):f[:,i]=.94*f[:,i-1]+rng.normal(size=2)
x=250+np.linspace(-2,2,n)[None,:]+2*np.cos(2*np.pi*np.arange(n)/24)[None,:]+20*V@f+.05*rng.normal(size=(864,n))
file=r/'data/processed/synthetic.nc'
with nc.Dataset(file,'w') as ds:
 for a,d in zip(['latitude','longitude','pressure','time'],[*dims,n]):ds.createDimension(a,d)
 v=ds.createVariable('temperature','f4',('latitude','longitude','pressure','time'));v[:]=x.reshape((*dims,n),order='F')
(file.with_suffix('.audit.json')).write_text(json.dumps({'status':'verified','output_sha256':hashlib.sha256(file.read_bytes()).hexdigest(),'fixture':'SYNTHETIC_ONLY'}))
start=datetime(2025,4,1,tzinfo=timezone.utc)
with (r/'data/available_time_index.csv').open('w') as out:
 w=csv.writer(out);w.writerow(['time','file','file_index'])
 for i in range(n):w.writerow([(start+timedelta(hours=i)).isoformat(),str(file),i+1])
(r/'validation/selftest.json').write_text(json.dumps({'status':'PASS','role':'SYNTHETIC_INTEGRATION_FIXTURE'}))
print(r)
