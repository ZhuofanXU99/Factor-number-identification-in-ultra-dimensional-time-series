"""Freeze the chronological experiment before fitting or scoring."""
from pathlib import Path
import json, hashlib
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
WINDOWS = [
    ('MAM','2025-04-01','2025-05-10','2025-05-17','2025-05-31'),
    ('JJA','2025-06-01','2025-08-03','2025-08-17','2025-08-31'),
    ('SON','2025-09-01','2025-11-02','2025-11-16','2025-11-30'),
    ('DJF','2025-12-01','2026-01-31','2026-02-14','2026-02-28'),
]
seasons = []
for name, start, train_end, val_end, test_end in WINDOWS:
    n = lambda end: int((pd.Timestamp(end)+pd.Timedelta(days=1)-pd.Timestamp(start))/pd.Timedelta(hours=1))
    seasons.append(dict(season=name,start=start,train_end=train_end,val_end=val_end,test_end=test_end,
                        train_n=n(train_end),final_n=n(val_end),total_n=n(test_end)))
protocol = dict(
    version='era5-seasonal-backtest-v1',created_date='2026-11-02',seasons=seasons,
    purpose='Retrospective chronological seasonal backtest: ER3 versus prespecified ranks 8,16,24; CPCA+joint LS and EOF',
    data=dict(source='../../v4_realdata_ERA5/data/processed',variable='temperature',frequency_hours=1,
              latitude=[15,55,.25],longitude=[70,140,.25],pressure_hpa=[100,125,150,175,200,225,250,300,350,400,450,500],expver=1),
    selectors=['r8','r16','r24','ER3'],fixed_ranks=[8,16,24],algorithms=['cpca_ls','eof'],
    er3=dict(alpha=.05,H=24,pairTol=.1,runLength=3,search='all available positive eigenvalues; common cap=min positive count minus 4; assert confirmed before cap',terminal_aggregation='max'),
    calibration=dict(m=99999,batch_size=1000,seedbase=1260000000,quantile='sorted eta[ceil(m*alpha)], no interpolation',generator='erv6.goe_pool exact beta=1 tridiagonal GOE'),
    preprocessing=dict(background=['intercept','actual_time_linear','cos24','sin24','cos12','sin12'],fit='training only; training reference reused for extrapolation',spatial_weighting='unweighted fitting; cosine latitude/equal pressure scoring'),
    forecast=dict(horizons=[6,24],origin_step_hours=6,origin_rule='00/06/12/18 UTC, origin >= evaluation start, all targets <= evaluation end; same origins for both horizons',
                  family='independent standardized ridge AR per factor, recursive',ar_orders=[1,24],ridge=[.0001,.001,.01],
                  ridge_objective='mean squared one-step loss + lambda * squared slopes; unpenalized intercept',
                  hyperparameter_selection='one p/lambda per season/algorithm/selector; minimize mean validation weighted MSE over the two horizons; ties prefer smaller p then larger lambda',
                  unstable_policy='exclude any candidate with AR spectral radius >=1 or nonfinite validation forecast; log all exclusions; if none stable fail explicitly',
                  refit='after selection refit background/rank/bases and AR on training+validation once; same selected p/lambda; unstable final fit is recorded, not silently replaced',
                  test_update='fixed model parameters, update observed factor history at each origin; no future targets used',
                  baselines=['persistence','seasonal24','background'],seasonal24='X[t+h-24], only h<=24'),
    representation=dict(role='held-out representation, not forecasting',score='all hourly test targets using frozen final dictionary; joint unweighted LS'),
    scoring=dict(main=['weighted_RMSE_K','weighted_MAE_K','skill_vs_persistence','skill_vs_background'],
                 secondary=['anomaly_R2','per_pressure_RMSE','spatial_RMSE','daily_paired_loss'],
                 inference='paired circular moving-block bootstrap of origin-level area-weighted losses, block 12 origins=72h, B=2000, seed=20261102; descriptive conditional intervals only',
                 rank_comparison='ER3 minus each fixed-rank model, same algorithm and origins; no test-based selection'),
    limitations=['Previously examined historical seasons; retrospective assessment, not untouched confirmatory test',
                 'MAM shorter continuous April-May window; no March 2026 data in May 2025 training',
                 'ERA5 retrospective temporal prediction; not a real-time operational weather forecast',
                 'GOE reference calibration does not establish nominal global false-positive rate under ERA5 dependence'],
)
dest=ROOT/'protocol.json'
text=json.dumps(protocol,ensure_ascii=False,indent=2)+'\n'
if dest.exists():
    assert dest.read_text()==text, 'Frozen protocol differs; do not overwrite'
else:
    dest.write_text(text)
(ROOT/'validation/protocol_sha256.txt').write_text(hashlib.sha256(dest.read_bytes()).hexdigest()+'\n')
pd.DataFrame(seasons).to_csv(ROOT/'tables/time_windows.csv',index=False)
print([(s['season'],s['train_n']-24,s['final_n']-24) for s in seasons])
