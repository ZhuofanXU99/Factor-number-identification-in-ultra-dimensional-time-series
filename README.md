# Identification of number of factors in ultra-dimensional time series with application to tensor factor models

MATLAB, R, C/C++ and Python source code accompanying the article and its supplementary material. The principal implementation is ER3, a bilateral eigenvalue-ratio procedure for estimating strong-factor counts, with CP tensor simulations and an ERA5 temperature application.

This repository contains five code directories, experiment configurations, and supporting documentation. Experimental results, raw or processed data, calibration pools, fitted models, plots, manuscript PDFs, logs, and compiled binaries are excluded.

## Code organization

| Directory | Purpose |
| --- | --- |
| `simulation/` | Tensor phase-transition simulations at lags 1 and 5. |
| `rankestimator/` | ER3/ER1/Log-ER selectors, lag scanning, GOE calibration, simulation workers, and scientific self-tests. |
| [`rankestimator_compare/`](rankestimator_compare/) | Paired ER3 and Chang et al. (2026) log-ER simulations for Tables 2 and 3, including G1–G6 and the high-dimensional matrix designs. |
| `combineHanCPandRankestimator/` | ER3-selected CP fits, reconstruction comparisons, and plotting code. Its historical `Plot_Figure4_ER3.m` filename corresponds to **Figure 5** in the current manuscript. |
| `realdata_ERA5/` | ERA5 estimation, chronological forecasting, window selection, and spatial diagnostics. The current continuous-spring analysis uses `full_spring_backtest/` and `complete_data_review/`. |

The original version prefixes have been removed from directory names, and references between these directories have been updated. Existing nested numerical dependencies within these directories are retained. Other historical project directories are outside this distribution.

`source_manifest.json` records the current path, SHA-256, and size of each of the **345 source files and 10 configuration files**, with original paths and hashes for the archived sources. It also identifies adapted and new comparison code.

## Requirements

- MATLAB; the original experiments used **R2026a**.
- A MATLAB-supported C compiler to build `goe_top2_mex.c` for the scientific self-test and full simulation entry point. The generated MEX binary is excluded. The lower-level `erv6.goe_pool` function also contains an `eigs` fallback.
- Python **3.10 or newer** for orchestration, scoring, and plotting. Install direct dependencies with `python3 -m pip install -r requirements.txt`.
- ERA5 acquisition helpers additionally use the packages in `requirements-era5.txt`, a Copernicus Climate Data Store account, and locally configured credentials.
- The Chang comparison uses R, Bash and a C++ compiler on Linux. See [setup and paired simulation commands](rankestimator_compare/README.md) for the pinned upstream sources, MATLAB-only G5/G6 path and resumable runs.
- Optional report rendering uses Poppler and suitable fonts.

The dependency lists are installation lists, not a frozen environment lockfile. Full historical workflows can require external code and generated inputs documented in [REPRODUCIBILITY.md](REPRODUCIBILITY.md).

## Core ER3 interface

In MATLAB, start in the repository root and add the required package directories:

```matlab
addpath('rankestimator');
addpath(fullfile('rankestimator', 'dependencies'));

% x contains descending, positive eigenvalue magnitudes at one spectral edge.
% xi is the calibrated lower-tail GOE threshold for the chosen T and alpha.
% rbar is the maximum candidate count; the last argument requests ER3.
[r, status, ratios] = er_branch(x, xi, rbar, 3);

% Y is d-by-(T+H), with the same observations used across all H lags.
[estimate, lagPath, spectra] = er_estimator(Y.' * Y, size(Y, 1), T, H, xi, 3);
```

The caller supplies `x`, `xi`, `rbar`, `Y`, `T`, and `H`. For the existing scientific verification using synthetic inputs:

```bash
cd rankestimator
matlab -batch "run_er_simulation('selftest')"
```

This builds the MEX and writes a local verification artifact under `validation/`, which Git ignores. Use each experiment's setup function or a fresh MATLAB session: multiple bundled packages share names such as `+loger`, `+cpfm`, and `+logercp`.

## Reproduction status

This is a source archive. Complete reproduction of all manuscript results from an empty checkout has not been verified. Some retained drivers read historical calibration pools, Gram matrices, fitted models, or CSV summaries, and some refer to historical sibling projects outside this distribution. Those external dependencies and generated inputs are not included.

The manuscript phase-transition discussion states **500 replications**, while the saved batch drivers in `simulation/` specify **250**. This discrepancy is documented without changing experiment parameters. Also, `realdata_ERA5/backtest/protocol.json` describes an earlier, incomplete-spring analysis; the current chronological splits are in `full_spring_backtest/protocol.json` and `complete_data_review/protocol.json`.

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for the paper-to-code map, external dependencies, and available standalone checks. `.gitignore` keeps generated data, results, figures, reports, and binaries out of ordinary commits.
