"""Freeze the updated review and verify raw data already downloaded in v4."""
from pathlib import Path
from datetime import datetime,timezone
import json,hashlib,shutil
import pandas as pd
import numpy as np
from netCDF4 import Dataset
ROOT=Path(__file__).resolve().parents[1];V6=ROOT.parent;V4=V6.parent/'v4_realdata_ERA5';OLD=V6/'full_spring_backtest'
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(8<<20),b''):h.update(b)
 return h.hexdigest()
def main():
 source=json.loads((OLD/'protocol.json').read_text());p={k:source[k] for k in ['seasons','data','algorithms','er3','forecast','scoring']}
 p.update(version='complete-data-master-20261103',created_utc=datetime.now(timezone.utc).isoformat(),scope='ERA5 East Asia real-data experiments; HCP and other datasets are unaffected',selectors=['ER3','r8','r16','r24'],fixed_ranks=[8,16,24],descriptive_ranks=[8,16,17,24],er3_alpha=[.05,.005,.001],loger_alpha=[.01,.05,.1,.2],descriptive_period='2025-03-01 through 2026-02-28',forecast_role='24h primary; 6h auxiliary only; full seasonal pretest windows; validation14 days; previously seen test dates',stability={'days':28,'rank':17,'directions':['early_to_late','late_to_early'],'note':'representation only; reverse direction is not a causal forecast'},holdout={'months':['2026-03','2026-04'],'training':'MAM2025 full-season dictionary/background','rank':['ER3',17],'note':'representation only; months previously inspected by historical work'},daily_diagnostic={'split':'first6 origin days vs last7, all13 days retained','decomposition':'representation residual + factor forecast mismatch + weighted cross term','note':'posthoc descriptive; no new model tuning'},update_policy='Recompute all four full-season models and fixed-rank 24h scores. Reuse verified complete-data window sweep; update rank17 temporal representation and March/April2026 transfer. Keep historical reports as provenance.',limitations=['Exploratory retrospective tests, not untouched confirmation','GOE thresholds do not calibrate global false-positive rate for ERA5 colored noise','No guarantee of all-season persistence gains','Descriptive full-season models never used for within-season forecast scores'])
 p['forecast']['hyperparameter_selection']='24h validation weighted MSE only'
 p['forecast']['horizons']=[24]
 protocol=ROOT/'protocol.json'
 if protocol.exists():
  saved=json.loads(protocol.read_text());p['created_utc']=saved['created_utc'];assert saved==p
 else:protocol.write_text(json.dumps(p,ensure_ascii=False,indent=2)+'\n')
 marker=json.loads((V4/'data/MARCH_2025_COMPLETION.json').read_text());assert marker['status']=='COMPLETE' and marker['hours']==744
 idx=pd.read_csv(V4/'data/available_time_index.csv');ts=pd.to_datetime(idx.time,utc=True);assert len(idx)==10224 and ts.is_unique and ts.diff().dropna().eq(pd.Timedelta(hours=1)).all()
 files=[]
 for file,g in idx.groupby('file'):
  f=Path(file);digest=sha(f);assert digest==json.loads(f.with_suffix('.audit.json').read_text())['output_sha256']
  with Dataset(f) as ds:
   actual=pd.to_datetime(np.asarray(ds['time'][:]),unit='h',utc=True)
   assert np.array_equal(actual.asi8,pd.to_datetime(g.time,utc=True).array.asi8)
   assert ds['temperature'].shape==(161,281,12,len(g));assert str(ds.expver)=='1'
   assert np.array_equal(ds['latitude'][:],np.arange(15,55.01,.25)) and np.array_equal(ds['longitude'][:],np.arange(70,140.01,.25))
   assert np.array_equal(ds['pressure'][:],p['data']['pressure_hpa'])
  files.append(dict(file=f.name,start=str(actual[0]),end=str(actual[-1]),hours=len(g),bytes=f.stat().st_size,sha256=digest))
 pd.DataFrame(files).to_csv(ROOT/'tables/data_inventory.csv',index=False)
 months=idx.assign(month=ts.dt.strftime('%Y-%m')).groupby('month').size().reset_index(name='hours');months['role']=np.where(months.month<='2026-02','main four-season descriptive and chronological backtests','previously seen transfer diagnostic; not untouched test');months.to_csv(ROOT/'tables/months.csv',index=False)
 for s in p['seasons']:
  name=s['season'];m=json.loads((OLD/f'cache/{name}_full/metadata.json').read_text());assert sha(m['binary_path'])==m['raw_sha256'];m['case_id']=name
  (ROOT/f'cache/{name}').mkdir(exist_ok=True);(ROOT/f'cache/{name}/metadata.json').write_text(json.dumps(m,indent=2)+'\n')
  (ROOT/f'results/{name}').mkdir(exist_ok=True)
  for phase in ['development','final']:
   link=ROOT/f'results/{name}/{phase}'
   if not link.exists():link.symlink_to(OLD/f'results/{name}_full/{phase}',target_is_directory=True)
 (ROOT/'check/data.json').write_text(json.dumps(dict(status='PASS',hours=len(idx),files=len(files),missing=0,duplicates=0,protocol_sha256=sha(protocol)),indent=2)+'\n')
 print('PREPARED',len(idx),'hours',flush=True)
if __name__=='__main__':main()
