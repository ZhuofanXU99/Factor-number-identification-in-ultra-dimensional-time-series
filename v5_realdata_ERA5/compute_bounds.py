#!/usr/bin/env python3
"""Compute the combined per-lag rank bounds from frozen v4 paths."""
from pathlib import Path
import json
import pandas as pd

V4 = Path('/home/xuzf/Projects_v1/CP_TimeSeries_Exp/v4_realdata_ERA5')
V5 = Path('/home/xuzf/Projects_v1/CP_TimeSeries_Exp/v5_realdata_ERA5')
OUT = V5 / 'bounds'
OUT.mkdir(parents=True, exist_ok=True)
rows = []
summary = []
for name in ['DJF', 'MAM', 'JJA', 'SON']:
    p = V4 / 'results' / name / 'rank_path.csv'
    d = pd.read_csv(p)
    expected = list(range(1, 25))
    observed = d['lag'].astype(int).tolist()
    if observed != expected:
        raise RuntimeError(f'{name}: expected complete lag path 1:24, got {observed}')
    d['L_h'] = d[['rPlus', 'rMinus']].max(axis=1).astype(int)
    d['U_h'] = (d['rPlus'] + d['rMinus']).astype(int)
    lhmax = int(d['L_h'].max())
    umin, umax = int(d['U_h'].min()), int(d['U_h'].max())
    Lstar = max(lhmax, umax - umin)
    Ustar = umax
    d.to_csv(OUT / f'{name}_per_lag_bounds.csv', index=False)
    for _, r in d.iterrows():
        rows.append(dict(dataset=name, lag=int(r.lag), rPlus=int(r.rPlus),
                         rMinus=int(r.rMinus), L_h=int(r.L_h), U_h=int(r.U_h),
                         pairAccepted=bool(r.pairAccepted),
                         usedForEstimation=bool(r.usedForEstimation),
                         isStop=bool(r.isStop), postStopDiagnostic=bool(r.postStopDiagnostic)))
    rd = json.load(open(V4 / 'results' / name / 'rank_diagnostics.json'))
    rank = rd.get('rank', {})
    if isinstance(rank, dict):
        rlog = rank.get('rs', rank.get('r_hat'))
        status = rank.get('status')
    else:
        rlog, status = rank, None
    summary.append(dict(dataset=name, n_lag=len(d), lag_min=int(d.lag.min()), lag_max=int(d.lag.max()),
                        max_L_h=lhmax, min_U_h=umin, max_U_h=umax, L_star=Lstar, U_star=Ustar,
                        loger_rank=rlog, loger_status=status,
                        source_rank_path=str(p)))
pd.DataFrame(rows).to_csv(OUT / 'ERA5_per_lag_bounds.csv', index=False)
pd.DataFrame(summary).to_csv(OUT / 'ERA5_combined_bounds.csv', index=False)
json.dump({'formula': {'L_h':'max(rPlus,rMinus)', 'U_h':'rPlus+rMinus',
                       'L_star':'max(max_h L_h, max_h U_h - min_h U_h)', 'U_star':'max_h U_h'},
           'datasets':summary, 'source':'v4 frozen rank_path.csv'},
          open(OUT / 'ERA5_combined_bounds.json','w'), indent=2)
print(pd.DataFrame(summary).to_string(index=False))
