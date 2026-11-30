"""Complete March 2025 in v4, reusing the audited March 18--31 extension.

The historical acquisition scripts target April 2025--April 2026. This entry
point owns the March extension and writes expanded indexes only after all
10224 archive hours pass integrity and chronological checks. Existing index
files and the manifest are backed up before the first extension.
"""
import argparse,csv,fcntl,json,logging,os,shutil
from datetime import datetime,timedelta,timezone
from pathlib import Path
import numpy as np
import netCDF4 as nc
from era5_io import atomic_json,sha256,request_for,audit_grib,LEVELS
from download_era5 import run_block
from convert_era5 import convert

ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data';RAW=DATA/'raw';OUT=DATA/'processed'
SOURCE=ROOT.parent/'v6_realdata_ERA5/window_sensitivity/data'
SNAP=DATA/'archive_snapshots/pre_march2025'
def now():return datetime.now(timezone.utc).isoformat()
def copy_checked(source,target,expected):
    assert sha256(source)==expected, f'Changed source: {source}'
    if target.exists():assert sha256(target)==expected, f'Conflicting destination: {target}';return
    tmp=target.with_suffix(target.suffix+'.importing');shutil.copy2(source,tmp)
    assert sha256(tmp)==expected;os.replace(tmp,target)

def backup_inventory():
    SNAP.mkdir(parents=True,exist_ok=True)
    if (SNAP/'snapshot.json').exists():return
    files={}
    for name in ['available_time_index.csv','time_index.csv','DATA_MANIFEST.json']:
        src=DATA/name;target=SNAP/name
        if target.exists():assert sha256(target)==sha256(src)
        else:shutil.copy2(src,target)
        files[name]=sha256(target)
    old=json.loads((SNAP/'DATA_MANIFEST.json').read_text());assert old['hours']==9480 and old['status']=='VERIFIED'
    atomic_json(SNAP/'snapshot.json',dict(created_utc=now(),files=files,hours=9480))

def import_existing():
    key='era5_t_20250318_31';grib=SOURCE/'raw'/f'{key}.grib';netcdf=SOURCE/'processed'/f'{key}.nc'
    old_raw=json.loads(grib.with_suffix('.audit.json').read_text());old_nc=json.loads(netcdf.with_suffix('.audit.json').read_text())
    req=json.loads(grib.with_suffix('.request.json').read_text());assert req==request_for(2025,3,list(range(18,32)))
    assert old_raw['status']=='verified' and old_nc['status']=='verified' and old_raw['sha256']==old_nc['source_sha256']
    copy_checked(grib,RAW/grib.name,old_raw['sha256']);copy_checked(netcdf,OUT/netcdf.name,old_nc['output_sha256'])
    atomic_json(RAW/f'{key}.request.json',req)
    audit=audit_grib(RAW/grib.name,req)
    audit.update(tag='20250318_31',request=str(RAW/f'{key}.request.json'),target=str(RAW/grib.name),imported_from=str(grib))
    atomic_json(RAW/f'{key}.audit.json',audit)
    old_nc.update(file=str(OUT/netcdf.name),source=str(RAW/grib.name),imported_from=str(netcdf))
    atomic_json(OUT/f'{key}.audit.json',old_nc)
    print('IMPORTED March18-31: 336 hours, original v6 files retained',flush=True)

def validate_netcdf(path,audit,full_values):
    assert sha256(path)==audit['output_sha256']
    with nc.Dataset(path) as ds:
        assert int(ds.expver)==1 and ds['temperature'].units=='K'
        assert ds['temperature'].dimensions==('latitude','longitude','pressure','time')
        assert np.array_equal(ds['latitude'][:],np.arange(15,55.001,.25))
        assert np.array_equal(ds['longitude'][:],np.arange(70,140.001,.25))
        assert np.array_equal(ds['pressure'][:],LEVELS)
        times=nc.num2date(ds['time'][:],ds['time'].units,only_use_cftime_datetimes=False)
        strings=[datetime(t.year,t.month,t.day,t.hour,t.minute,t.second,tzinfo=timezone.utc).isoformat() for t in times]
        assert strings==audit['times'] and len(strings)==audit['hours']
        if full_values:
            low=np.inf;high=-np.inf
            for j in range(0,len(strings),24):
                values=ds['temperature'][:,:,:,j:j+24]
                assert not np.ma.getmaskarray(values).any() and np.isfinite(values).all()
                low=min(low,float(values.min()));high=max(high,float(values.max()))
            for s in audit['sentinels']:
                actual=ds['temperature'][s['latitude_index']-1,s['longitude_index']-1,s['pressure_index']-1,s['time_index']-1]
                assert abs(float(actual)-s['value'])<1e-8
            return dict(file=str(path),hours=len(strings),start=strings[0],end=strings[-1],min_K=low,max_K=high,sha256=audit['output_sha256'],bytes=path.stat().st_size)

def publish_inventory():
    audits=[];march=[]
    for file in sorted(OUT.glob('era5_t_*.audit.json')):
        a=json.loads(file.read_text());assert a['status']=='verified'
        path=file.with_suffix('').with_suffix('.nc');assert Path(a['file']).resolve()==path.resolve()
        is_march=path.name.startswith('era5_t_202503')
        info=validate_netcdf(path,a,is_march)
        if is_march:march.append(info)
        audits.append(a)
    rows=sorted([dict(time=t,file=a['file'],file_index=i+1) for a in audits for i,t in enumerate(a['times'])],key=lambda r:r['time'])
    times=[datetime.fromisoformat(r['time']) for r in rows];assert len(rows)==10224 and len(set(times))==10224
    assert times[0]==datetime(2025,3,1,tzinfo=timezone.utc) and times[-1]==datetime(2026,4,30,23,tzinfo=timezone.utc)
    assert all(b-a==timedelta(hours=1) for a,b in zip(times,times[1:]))
    assert len(march)==2 and sum(a['hours'] for a in march)==744
    with (SNAP/'available_time_index.csv').open() as f:old=list(csv.DictReader(f))
    after=[dict(time=r['time'],file=r['file'],file_index=str(r['file_index'])) for r in rows if r['time']>='2025-04-01']
    assert after==old, 'Existing archive mappings changed'
    oldman=json.loads((SNAP/'DATA_MANIFEST.json').read_text());oldhash={a['file']:a['output_sha256'] for a in oldman['files']}
    assert all(a['output_sha256']==oldhash[a['file']] for a in audits if a['file'] in oldhash)
    for target,content in [(DATA/'available_time_index.csv',rows),(DATA/'time_index.csv',rows),(DATA/'march2025_time_index.csv',[r for r in rows if r['time']<'2025-04-01'])]:
        tmp=target.with_suffix('.csv.partial')
        with tmp.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=['time','file','file_index']);w.writeheader();w.writerows(content)
        os.replace(tmp,target)
    manifest=dict(status='VERIFIED',hours=len(rows),expected_hours=10224,blocks=len(audits),area_N_W_S_E=[55,70,15,140],dims=[161,281,12],index_sha256=sha256(DATA/'available_time_index.csv'),files=audits,
                  start_utc=times[0].isoformat(),end_utc=times[-1].isoformat(),updated_utc=now(),extension='March 2025 completed; prior 9480-hour index/manifest in archive_snapshots/pre_march2025')
    atomic_json(DATA/'DATA_MANIFEST.json',manifest)
    summary=dict(status='COMPLETE',verified_utc=now(),month='2025-03',hours=744,fields=744*12,downloaded_hours=408,reused_hours=336,netcdf_blocks=march,
                 archive_hours=10224,archive_blocks=len(audits),archive_start_utc=times[0].isoformat(),archive_end_utc=times[-1].isoformat(),missing_hours=0,duplicate_hours=0,
                 old_9480_hours_preserved=True,old_netcdf_hashes_unchanged=True,march_index_sha256=sha256(DATA/'march2025_time_index.csv'),full_index_sha256=manifest['index_sha256'],
                 pressure_hpa=LEVELS,grid=[161,281,12],area_N_W_S_E=[55,70,15,140],grid_degrees=.25,expver=1)
    atomic_json(DATA/'MARCH_2025_COMPLETION.json',summary)
    lines=['# 2025年3月东亚ERA5数据补齐记录','',f'核验完成时间（UTC）：{summary["verified_utc"]}。','',
           '2025-03-01 00:00—2025-03-31 23:00 UTC，744个逐小时场；12个气压层，共8928个小时-层字段。',
           '3月1—17日（408小时）从CDS新下载；3月18—31日（336小时）从已核验的v6窗口实验数据复制归档，原v6文件保留。','',
           '| 时间段 | 小时 | NetCDF |','| --- | ---: | --- |']
    for a in march:lines.append(f'| {a["start"][:10]}—{a["end"][:10]} | {a["hours"]} | [处理文件](../data/processed/{Path(a["file"]).name}) |')
    lines += ['', '数据口径：15–55°N、70–140°E；0.25°；ERA5 pressure-level temperature，单位K；expver=1；100/125/150/175/200/225/250/300/350/400/450/500 hPa。',
              '', '核验：原始GRIB逐字段语义、坐标、时间、层、有限值；NetCDF完整3月数值扫描、坐标/时间/层、sentinel、SHA-256；完整档案10224小时连续且无重复/缺失。原9480小时的文件哈希及索引映射保持一致。',
              '', '数据总覆盖已扩展为2025-03-01—2026-04-30，共10224小时、26个NetCDF文件。原索引及manifest已备份到data/archive_snapshots/pre_march2025。',
              '', '[3月独立索引](../data/march2025_time_index.csv) · [完整索引](../data/time_index.csv) · [核验JSON](../data/MARCH_2025_COMPLETION.json)。',
              '', '重新核验并发布扩展索引：`python3 scripts/complete_march2025.py --verify-only`。旧acquire_data/convert_era5主程序的覆盖合同仍为2025-04—2026-04，不用于发布此次扩展档案。未重跑任何预测或改变既有季节模型。','']
    (ROOT/'reports/MARCH_2025_COMPLETION_ZH.md').write_text('\n'.join(lines))
    print('COMPLETE March=744 archive=10224 missing=0 duplicate=0',flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--verify-only',action='store_true');args=ap.parse_args()
    logging.getLogger('ecmwf.datastores').setLevel(logging.ERROR)
    with (DATA/'.acquire.lock').open('w') as lock, (OUT/'.conversion.lock').open('w') as converter_lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);fcntl.flock(converter_lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        backup_inventory()
        if not args.verify_only:
            import_existing()
            import cdsapi
            client=cdsapi.Client(quiet=True,progress=False,timeout=60,retry_max=3,sleep_max=10)
            run_block(client,RAW,2025,3,list(range(1,18)),True,3)
            convert(RAW/'era5_t_20250301_17.grib',OUT,True)
            print('CONVERTED March01-17: 408 hours',flush=True)
        publish_inventory()
if __name__=='__main__':
    try:main()
    except Exception as exc:
        atomic_json(ROOT/'logs/march2025_error.json',dict(status='FAILED',error_type=type(exc).__name__,utc=now()))
        print('FAILED',type(exc).__name__,flush=True)
        raise SystemExit(2)
