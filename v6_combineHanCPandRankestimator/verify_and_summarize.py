"""Independent ER3 replay, same-sample fit checks, and figure statistics.

Run after Run_ER3_HanCP and Audit_ER3_HanCP_Refit. No MATLAB engine required.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parent


def er3_branch(x, xi):
    theta = np.asarray(x)[1:12] / np.asarray(x)[:11]
    for k in range(9):
        if np.all(theta[k:k+3] > xi):
            return k
    raise AssertionError('An ER3 branch did not confirm within the original cap.')


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=2e-13, atol=1e-13, equal_nan=True)


def main():
    manifest = json.loads((ROOT/'validation/source_manifest.json').read_text())
    for item in manifest:
        if item['local'] is not None:
            actual = hashlib.sha256((ROOT/item['local']).read_bytes()).hexdigest()
            assert actual == item['sha256'], item['local']
    fits = pd.read_csv(ROOT/'results/fit_trials.csv')
    ranks = pd.read_csv(ROOT/'results/rank_trials.csv')
    paths = pd.read_csv(ROOT/'results/rank_paths.csv')
    fig = pd.read_csv(ROOT/'results/figure4_data.csv')
    cal = json.loads((ROOT/'results/calibration.json').read_text())
    pools = loadmat(ROOT/'inputs/calibration_pools.mat', simplify_cells=True)['pools']
    xi = np.sort(pools[1]['eta'])[4999]
    assert xi == cal['xi']
    checks = []
    for rep in range(1, 101):
        z = loadmat(ROOT/f'inputs/cp/job_{rep:05d}.mat', simplify_cells=True)['result']
        rp = np.array([er3_branch(x, xi) for x in z['sp']['upper']])
        rm = np.array([er3_branch(x, xi) for x in z['sp']['lower']])
        chi = np.array([np.inf if a != b else
                        (0.0 if a == 0 else np.max(np.abs(u[:a]-l[:a])))
                        for a, b, u, l in zip(rp, rm, z['sp']['upper'], z['sp']['lower'])])
        accepted = np.flatnonzero(chi <= .1)
        h = accepted[0] if len(accepted) else 23
        rank = rp[h] if len(accepted) else max(rp[h], rm[h])
        rr = ranks[(ranks.rep == rep) & (ranks.method == 'er3')].iloc[0]
        assert rr['rank'] == rank and rr.stopLag == h+1
        assert rr.status == ('accepted' if len(accepted) else 'terminal')
        pp = paths[(paths.rep == rep) & (paths.method == 'er3')].sort_values('lag')
        np.testing.assert_array_equal(pp.rPlus, rp)
        np.testing.assert_array_equal(pp.rMinus, rm)
        close(pp.chi, chi)
        assert max(rp.max(), rm.max()) < 8
        ff = fits[fits.rep == rep]
        assert len(ff) == 6 and np.all(ff.seed == 720261009+rep)
        for row in ff.itertuples():
            requested = 3 if row.policy == 'oracle' else int(ranks[(ranks.rep == rep) & (ranks.method == row.policy)]['rank'].iloc[0])
            assert row.fitRank == requested
            src = [v for v in z['fixedFits'] if v['fitRank'] == requested and v['algorithm'] == row.algorithm]
            assert len(src) == 1
            for metric in ('angle', 'signalHS', 'iterations', 'converged'):
                close(getattr(row, metric), src[0][metric])
            if row.fitRank != 3:
                assert row.angle == 1 and row.logAngle == 0
        checks.append(dict(rep=rep, seed=z['seed'], rank=int(rank), stopLag=int(h+1),
                           all24BranchesMatch=True, all6FitMappingsMatch=True))
    # The blue boxes exactly reproduce the manuscript baseline; old Log-ER
    # is reproduced separately as a reference, never relabelled as ER3.
    reference = pd.read_csv(ROOT/'inputs/figure4_loger_reference.csv')
    for policy, aggregation in [('oracle', 'oracle'), ('loger', 'max')]:
        for algorithm in ('cpca', 'hope'):
            a = fits[(fits.policy == policy) & (fits.algorithm == algorithm)].sort_values('rep')
            b = reference[(reference.variant == 'cal') & (reference.rank_aggregation == aggregation)
                          & (reference.algorithm == algorithm)].sort_values('rep')
            assert len(a) == len(b) == 100
            for col in ('seed', 'fitRank', 'angle', 'signalHS', 'iterations', 'converged'):
                close(a[col], b[col])
    reference = pd.read_csv(ROOT/'inputs/v6_reconstruction_reference.csv')
    for algorithm in ('cpca', 'hope'):
        a = fits[(fits.policy == 'er3') & (fits.algorithm == algorithm)].sort_values('rep')
        b = reference[(reference.tier == 'refined') & (reference.method == 'er3') &
                      (reference.alpha == .05) & (reference.algorithm == algorithm)].sort_values('rep')
        assert len(a) == len(b) == 100
        for col in ('seed', 'fitRank', 'angle', 'signalHS', 'iterations', 'converged'):
            close(a[col], b[col])
    assert len(fig) == 400 and set(fig.policy) == {'oracle', 'er3'}
    close(fig.logAngle, np.log(np.maximum(fig.angle, 1e-12)))
    close(fig.logSignalHS, np.log(np.maximum(fig.signalHS, 1e-12)))
    pd.testing.assert_frame_equal(fig, fits[fits.policy != 'loger'].reset_index(drop=True))
    summary = []
    for (policy, algorithm), g in fits.groupby(['policy', 'algorithm']):
        assert len(g) == 100 and g.rep.nunique() == 100
        for metric in ('angle', 'signalHS', 'logAngle', 'logSignalHS'):
            v = g[metric].to_numpy()
            q1, med, q3 = np.quantile(v, [.25, .5, .75], method='linear')
            iqr = q3-q1
            inside = v[(v >= q1-1.5*iqr) & (v <= q3+1.5*iqr)]
            summary.append(dict(policy=policy, algorithm=algorithm, metric=metric, n=len(v),
                                mean=np.mean(v), std=np.std(v, ddof=1), q25=q1, median=med, q75=q3,
                                whiskerLow=min(inside), whiskerHigh=max(inside),
                                outliers=int(np.sum((v < min(inside)) | (v > max(inside)))),
                                iterationLimit=int(g.iterationLimit.sum())))
    pd.DataFrame(summary).to_csv(ROOT/'results/loss_summary.csv', index=False)
    paired = []
    for algorithm in ('cpca', 'hope'):
        for metric in ('angle', 'signalHS', 'logAngle', 'logSignalHS'):
            w = fits[fits.algorithm == algorithm].pivot(index='rep', columns='policy', values=metric)
            for baseline in ('oracle', 'loger'):
                delta = w.er3-w[baseline]
                se = delta.std(ddof=1)/np.sqrt(100)
                paired.append(dict(algorithm=algorithm, metric=metric, contrast='er3-'+baseline,
                                   meanDifference=delta.mean(), mcSE=se,
                                   ci95Low=delta.mean()-1.96*se, ci95High=delta.mean()+1.96*se))
    pd.DataFrame(paired).to_csv(ROOT/'results/paired_comparisons.csv', index=False)
    rank_summary = []
    for method, g in ranks.groupby('method'):
        rank_summary.append(dict(method=method, n=len(g), correct=int((g['rank'] == 3).sum()),
                                 under=int((g['rank'] < 3).sum()), over=int((g['rank'] > 3).sum()),
                                 rank2=int((g['rank'] == 2).sum()), rank3=int((g['rank'] == 3).sum()),
                                 rank4=int((g['rank'] == 4).sum()), rank5=int((g['rank'] == 5).sum()),
                                 accepted=int((g.status == 'accepted').sum()),
                                 terminal=int((g.status == 'terminal').sum())))
    pd.DataFrame(rank_summary).to_csv(ROOT/'results/rank_summary.csv', index=False)
    pd.DataFrame(checks).to_csv(ROOT/'validation/python_replay.csv', index=False)
    audit = pd.read_csv(ROOT/'validation/refit_rep0005/refit_comparison.csv')
    assert len(audit) == 4 and audit.passed.all() and set(audit['rank']) == {3, 5}
    validation = dict(status='PASS', replications=100, independentER3LagReplays=2400,
                      sourceFilesHashed=sum(x['local'] is not None for x in manifest),
                      originalFigure4OracleExact=True, originalLogERMaxExact=True,
                      priorV6ER3Exact=True, all600FitMappingsMatch=True, all400FigureRowsFinite=True,
                      freshRefitRep=5, freshRefitRanks=[3, 5], freshRefitFits=4,
                      freshRefitMaxLossDifference=float(audit.maxErrorDifference.max()))
    (ROOT/'validation/python_validation.json').write_text(json.dumps(validation, indent=2)+'\n')
    print(json.dumps(validation, indent=2))


if __name__ == '__main__':
    main()
