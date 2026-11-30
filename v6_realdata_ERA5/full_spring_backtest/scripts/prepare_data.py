"""Read March from the completed v4 archive and reuse verified raw caches."""
from pathlib import Path
import json,hashlib
import numpy as np
import netCDF4
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parent/'backtest';V4=ROOT.parents[1]/'v4_realdata_ERA5';P=json.loads((ROOT/'protocol.json').read_text())
def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
    return h.hexdigest()
status=json.loads((V4/'data/MARCH_2025_COMPLETION.json').read_text());assert status['status']=='COMPLETE' and status['hours']==744
for s in P['seasons']:
    season=s['season'];old=json.loads((BASE/'cache'/season/'metadata.json').read_text());binary=BASE/'cache'/season/'temperature.bin';assert digest(binary)==old['raw_sha256']
    meta=old.copy()
    if season=='MAM':
        full=ROOT/'cache/MAM_complete';full.mkdir(exist_ok=True)
        if (full/'metadata.json').exists():meta=json.loads((full/'metadata.json').read_text());binary=Path(meta['binary_path'])
        else:
            target=full/'temperature.bin';arr=np.memmap(target,dtype='<f4',mode='w+',shape=(2208,old['d']));at=0;sources=[]
            for name in ['era5_t_20250301_17','era5_t_20250318_31']:
                path=V4/'data/processed'/f'{name}.nc';audit=json.loads(path.with_suffix('.audit.json').read_text());assert digest(path)==audit['output_sha256']
                with netCDF4.Dataset(path) as ds:
                    n=len(ds['time']);assert ds['temperature'].dimensions==('latitude','longitude','pressure','time')
                    for lo in range(0,n,24):
                        y=np.asarray(ds['temperature'][:,:,:,lo:lo+24]);assert np.isfinite(y).all();arr[at+lo:at+lo+len(y[0,0,0])]=y.transpose(3,2,1,0).reshape(-1,old['d'])
                at+=n;sources.append(dict(file=str(path),sha256=audit['output_sha256']))
            assert at==744;raw=np.memmap(binary,dtype='<f4',mode='r',shape=(old['n'],old['d']))
            for lo in range(0,old['n'],48):arr[744+lo:744+lo+48]=raw[lo:lo+48]
            arr.flush();del arr
            binary=target;meta.update(n=2208,start_unix=int(pd.Timestamp('2025-03-01',tz='UTC').timestamp()),raw_sha256=digest(binary),march_sources=sources,binary_path=str(binary))
            (full/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    for q in [q for q in P['cases'] if q['season']==season]:
        folder=ROOT/'cache'/q['case_id'];folder.mkdir(exist_ok=True);shift=int((pd.Timestamp(q['start'],tz='UTC').timestamp()-meta['start_unix'])/3600)
        cm={**meta,'n':q['total_n'],'start_unix':int(pd.Timestamp(q['start'],tz='UTC').timestamp()),'binary_path':str(binary),'offset_hours':shift,'case_id':q['case_id']}
        (folder/'metadata.json').write_text(json.dumps(cm,indent=2)+'\n');result=ROOT/'results'/q['case_id'];result.mkdir(exist_ok=True)
        if q['window']=='full' and season!='MAM':
            for phase in ['development','final']:
                link=result/phase
                if not link.exists():link.symlink_to(BASE/'results'/season/phase,target_is_directory=True)
        print('READY',q['case_id'],q['final_days'],flush=True)
