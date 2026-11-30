"""Acquire just the 14 earlier days needed for the enlarged spring window."""
from pathlib import Path
import sys,json,time,logging
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT.parents[1]/'v4_realdata_ERA5/scripts'))
import cdsapi
from era5_io import request_for,atomic_json,DATASET
from download_era5 import run_block
from convert_era5 import convert
logging.getLogger('ecmwf.datastores').setLevel(logging.ERROR)
raw=ROOT/'data/raw';out=ROOT/'data/processed'
client=cdsapi.Client(quiet=True,progress=False,timeout=60,retry_max=3,sleep_max=10)
try:
    run_block(client,raw,2025,3,list(range(18,32)),True,3)
    audit=convert(raw/'era5_t_20250318_31.grib',out,True)
    atomic_json(ROOT/'data/march_status.json',dict(status='COMPLETE',hours=audit['hours'],file=audit['file'],sha256=audit['output_sha256']))
    print('MARCH_COMPLETE',audit['hours'],flush=True)
except Exception as exc:
    atomic_json(ROOT/'data/march_status.json',dict(status='FAILED',error_type=type(exc).__name__))
    print('MARCH_FAILED',type(exc).__name__,flush=True)
    raise SystemExit(2)
