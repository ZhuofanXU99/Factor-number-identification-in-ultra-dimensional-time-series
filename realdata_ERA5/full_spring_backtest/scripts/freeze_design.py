"""Complete-season baseline and common fixed-length windows; 24h focus."""
from pathlib import Path
import json,hashlib
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parent/'backtest'
old=json.loads((BASE/'protocol.json').read_text());seasons=[];cases=[]
for s in old['seasons']:
    s=s.copy()
    if s['season']=='MAM':s.update(start='2025-03-01',train_end='2025-05-03',train_n=64*24,final_n=78*24,total_n=92*24)
    seasons.append(s)
    for label,days in [('w28',28),('w42',42),('w56',56),('w70',70),('full',s['final_n']//24)]:
        q=s.copy();q.update(case_id=s['season']+'_'+label,window=label,final_days=days,train_days=days-14,train_n=(days-14)*24,final_n=days*24,total_n=(days+14)*24)
        q['test_start']=(pd.Timestamp(s['val_end'])+pd.Timedelta(days=1)).strftime('%Y-%m-%d');q['start']=(pd.Timestamp(q['test_start'])-pd.Timedelta(days=days)).strftime('%Y-%m-%d');q['crosses_season_boundary']=False
        cases.append(q)
p={**old,'version':'era5-complete-spring-window-v1','created_date_utc':pd.Timestamp.now(tz='UTC').strftime('%Y-%m-%d'),
 'purpose':'Exploratory four-season 24h comparison after completing March2025; common 14-day validation and original test dates',
 'seasons':seasons,'cases':cases,'selectors':['ER3'],'fixed_ranks':[],'data':{**old['data'],'source':'../../v4_realdata_ERA5/data/processed','spring_coverage':'2025-03-01 to 2025-05-31'},
 'window_grid':{'final_days':[28,42,56,70,'full seasonal pretest: MAM/JJA78 SON77 DJF76'],'validation_days':14,'test_days':14,'test_dates':'unchanged from earlier reports','all_windows_within_season':True},
 'forecast':{**old['forecast'],'horizons':[24],'hyperparameter_selection':'24h validation weighted MSE only; ties prefer lower AR order then larger ridge','window_selection':'minimum 24h validation RMSE per season/algorithm; ties prefer longer training; test-best windows separately labelled diagnostic'},
 'limitations':old['limitations']+['Exploratory follow-up after prior test scores examined; all 20 windows retained','Spring validation now May4-17,14 days; prior spring used May11-17,7 days. Both data availability and validation design changed'],
 'stopping_rule':'exactly five windows per season, no test-driven expansion'}
dest=ROOT/'protocol.json'
if dest.exists():
    saved=json.loads(dest.read_text());p['created_date_utc']=saved['created_date_utc'];assert saved==p
else:dest.write_text(json.dumps(p,ensure_ascii=False,indent=2)+'\n')
(ROOT/'validation/protocol_sha256.txt').write_text(hashlib.sha256(dest.read_bytes()).hexdigest()+'\n')
pd.DataFrame(cases).to_csv(ROOT/'tables/windows.csv',index=False)
print('Frozen 20 windows, 40 models; common 14-day validation')
