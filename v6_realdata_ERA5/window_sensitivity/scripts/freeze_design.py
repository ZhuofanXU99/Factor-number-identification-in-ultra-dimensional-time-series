"""Freeze the finite, post-hoc window sweep before new test scoring."""
from pathlib import Path
import json,hashlib
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parent/'backtest'
original=json.loads((BASE/'protocol.json').read_text());cases=[]
for season in original['seasons']:
    for label,shift in [('short28',28),('short14',14),('original',0),('long14',-14)]:
        s=season.copy();s['case_id']=s['season']+'_'+label;s['window']=label;s['start_shift_days']=shift
        s['start']=(pd.Timestamp(s['start'])+pd.Timedelta(days=shift)).strftime('%Y-%m-%d')
        for field in ['train_n','final_n','total_n']:s[field]-=shift*24
        s['final_days']=s['final_n']//24;s['train_days']=s['train_n']//24
        s['test_start']=(pd.Timestamp(s['val_end'])+pd.Timedelta(days=1)).strftime('%Y-%m-%d')
        s['crosses_season_boundary']=label=='long14' and s['season']!='MAM'
        cases.append(s)
p={**original,'version':'era5-window-sensitivity-v1','purpose':'Exploratory 24h window sensitivity after earlier test results were examined; all attempts reported',
   'cases':cases,'seasons':original['seasons'],'selectors':['ER3'],'fixed_ranks':[],
   'window_grid':dict(start_shift_days=[28,14,0,-14],validation_and_test_dates='unchanged',training='start moved only; all other spatial estimation settings identical',
                      longer_window='14 days earlier; MAM adds March18-31 from matching CDS data, others include previous seasonal boundary'),
   'forecast':{**original['forecast'],'horizons':[24],'origin_rule':'same original 52 test origins and targets; same validation origins',
              'hyperparameter_selection':'minimize 24h validation weighted MSE; same AR grid, stable-candidate rule and tie-break as original',
              'window_selection':'choose per-season/per-algorithm window by validation RMSE only; report test-minimum window separately as descriptive optimistic diagnostic'},
   'limitations':original['limitations']+['Post-hoc window exploration prompted by negative test results; no confirmatory interpretation','No guarantee of beating persistence in all seasons; retain every window score'],
   'stopping_rule':'exactly four windows per season; no adaptive expansion based on test scores'}
path=ROOT/'protocol.json';content=json.dumps(p,ensure_ascii=False,indent=2)+'\n'
if path.exists():assert path.read_text()==content
else:path.write_text(content)
(ROOT/'validation/protocol_sha256.txt').write_text(hashlib.sha256(path.read_bytes()).hexdigest()+'\n')
pd.DataFrame(cases).to_csv(ROOT/'tables/windows.csv',index=False)
print(pd.DataFrame(cases)[['case_id','start','train_days','final_days','test_start']].to_string(index=False))
