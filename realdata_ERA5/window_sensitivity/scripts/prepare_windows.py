"""Build views of verified original raw temperatures; prepend 14 days for long windows."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
import pandas as pd
import netCDF4
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parent/'backtest';P=json.loads((ROOT/'protocol.json').read_text())
def digest(f):
    h=hashlib.sha256()
    with open(f,'rb') as stream:
        for b in iter(lambda:stream.read(8*1024**2),b''):h.update(b)
    return h.hexdigest()
for season in sys.argv[1:] or ['MAM','JJA','SON','DJF']:
    meta=json.loads((BASE/'cache'/season/'metadata.json').read_text());orig=BASE/'cache'/season/'temperature.bin'
    assert digest(orig)==meta['raw_sha256']
    raw=np.memmap(orig,dtype='<f4',mode='r',shape=(meta['n'],meta['d']))
    for s in [s for s in P['cases'] if s['season']==season]:
        folder=ROOT/'cache'/s['case_id'];folder.mkdir(exist_ok=True);out=folder/'metadata.json'
        if out.exists():continue
        shift=s['start_shift_days']*24;new={**meta,'n':s['total_n'],'start_unix':int(pd.Timestamp(s['start'],tz='UTC').timestamp()),'case_id':s['case_id'],'original_raw_sha256':meta['raw_sha256']}
        if shift>=0:
            new.update(binary_path=str(orig),offset_hours=shift,raw_sha256=meta['raw_sha256'])
        else:
            binary=folder/'temperature.bin';prefix_n=-shift
            if season=='MAM':
                nc=ROOT/'data/processed/era5_t_20250318_31.nc'
                if not nc.exists():print('WAIT_MARCH',flush=True);continue
                audit=json.loads(nc.with_suffix('.audit.json').read_text());assert audit['status']=='verified' and digest(nc)==audit['output_sha256']
                with netCDF4.Dataset(nc) as ds:
                    assert ds['temperature'].shape==(161,281,12,prefix_n) and int(ds.expver)==1
                    prefix=np.asarray(ds['temperature'][:]).transpose(3,2,1,0).reshape(prefix_n,meta['d'])
                new['prefix_source']=dict(file=str(nc),sha256=audit['output_sha256'])
            else:
                prev={'JJA':'MAM','SON':'JJA','DJF':'SON'}[season];pm=json.loads((BASE/'cache'/prev/'metadata.json').read_text());pf=BASE/'cache'/prev/'temperature.bin';assert digest(pf)==pm['raw_sha256'];pr=np.memmap(pf,dtype='<f4',mode='r',shape=(pm['n'],pm['d']))
                assert pm['end_unix']+3600==meta['start_unix'];prefix=pr[-prefix_n:]
                new['prefix_source']=dict(file=str(pf),sha256=pm['raw_sha256'],offset_hours=pm['n']-prefix_n)
            arr=np.memmap(binary,dtype='<f4',mode='w+',shape=(s['total_n'],meta['d']))
            arr[:prefix_n]=prefix
            for lo in range(0,meta['n'],48):arr[prefix_n+lo:prefix_n+lo+48]=raw[lo:lo+48]
            arr.flush();del arr
            new.update(binary_path=str(binary),offset_hours=0,raw_sha256=digest(binary))
        out.write_text(json.dumps(new,indent=2)+'\n')
        result=ROOT/'results'/s['case_id'];result.mkdir(exist_ok=True)
        if s['window']=='original':
            for phase in ['development','final']:
                link=result/phase
                if not link.exists():link.symlink_to(BASE/'results'/season/phase,target_is_directory=True)
        print('READY',s['case_id'],flush=True)
