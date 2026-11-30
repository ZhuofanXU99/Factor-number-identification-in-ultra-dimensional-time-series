"""Read verified raw NetCDF values; never reuse full-season residuals."""
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
import netCDF4

ROOT=Path(__file__).resolve().parents[1]
V4=ROOT.parents[1]/'v4_realdata_ERA5'
P=json.loads((ROOT/'protocol.json').read_text())
INDEX=pd.read_csv(V4/'data/available_time_index.csv')
INDEX['time']=pd.to_datetime(INDEX.time,utc=True)
EXPECTED=pd.read_csv(ROOT.parent/'er3_review/tables/data_inventory.csv').set_index('file')

def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
    return h.hexdigest()

for s in P['seasons']:
    name=s['season'];folder=ROOT/'cache'/name;folder.mkdir(exist_ok=True)
    if (folder/'metadata.json').exists():
        print('CACHE',name,flush=True);continue
    time=pd.date_range(s['start'],periods=s['total_n'],freq='h',tz='UTC')
    rows=INDEX.set_index('time').loc[time].reset_index(names='time')
    assert rows.time.nunique()==len(time)
    d=161*281*12
    arr=np.memmap(folder/'temperature.bin',dtype='<f4',mode='w+',shape=(len(time),d))
    sources=[]
    for file,g in rows.groupby('file',sort=False):
        f=Path(file);sha=digest(f);audit=json.loads(f.with_suffix('.audit.json').read_text())
        assert audit['status']=='verified' and sha==audit['output_sha256']
        assert audit['source_sha256']==EXPECTED.loc[f.name,'source_sha256']
        with netCDF4.Dataset(f) as ds:
            assert int(ds.expver)==1
            assert np.array_equal(ds['latitude'][:],np.arange(15,55.01,.25))
            assert np.array_equal(ds['longitude'][:],np.arange(70,140.01,.25))
            assert np.array_equal(ds['pressure'][:],P['data']['pressure_hpa'])
            v=ds['temperature'];assert v.dimensions==('latitude','longitude','pressure','time')
            inds=g.file_index.to_numpy()-1;assert np.all(np.diff(inds)==1)
            for k in range(0,len(inds),24):
                count=min(24,len(inds)-k);first=int(inds[k])
                raw=np.asarray(v[:,:,:,first:first+count],dtype=np.float32)
                assert np.isfinite(raw).all()
                block=raw.transpose(3,2,1,0).reshape(count,d)
                arr[g.index[k]:g.index[k]+count]=block
            actual=pd.to_datetime(netCDF4.num2date(ds['time'][inds],ds['time'].units,only_use_cftime_datetimes=False),utc=True)
            assert np.array_equal(actual.asi8,g.time.array.asi8)
        sources.append(dict(path=str(f),sha256=sha,start=str(g.time.iloc[0]),end=str(g.time.iloc[-1]),n=len(g)))
        print('READ',name,f.name,len(g),flush=True)
    arr.flush();del arr
    meta=dict(season=name,n=len(time),d=d,dims=[161,281,12],layout='little-endian float32; contiguous space with latitude fastest, longitude, pressure; then time',
              start_unix=int(time[0].timestamp()),end_unix=int(time[-1].timestamp()),sources=sources,
              raw_sha256=digest(folder/'temperature.bin'))
    (folder/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    print('PREPARED',name,len(time),flush=True)
