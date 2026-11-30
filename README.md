# Identification of number of factors in ultra-dimensional time series with application to tensor factor models

MATLAB and Python source code accompanying the article and its supplementary material. The principal implementation is ER3, a bilateral eigenvalue-ratio procedure for estimating strong-factor counts, with CP tensor simulations and an ERA5 temperature application.

This repository contains source code, experiment configurations, and documentation. Experimental results, raw or processed data, calibration pools, fitted models, plots, manuscript PDFs, logs, and compiled binaries are excluded.

## Code organization

The original relative directory layout is retained because the experiment scripts reference sibling projects. The three `v6` directories contain the main implementation and analysis. Earlier directories supply simulation generators, numerical dependencies, preprocessing, and historical comparisons used by those scripts; they are not interchangeable versions of the current paper's protocol.

| Directory | Purpose |
| --- | --- |
| `v6_rankestimator/` | ER3/ER1/Log-ER selectors, lag scanning, GOE calibration, simulation workers, and scientific self-tests. |
| `v6_combineHanCPandRankestimator/` | ER3-selected CP fits, reconstruction comparisons, and plotting code. Its historical `Plot_Figure4_ER3.m` filename corresponds to **Figure 5** in the current manuscript. |
| `v6_realdata_ERA5/` | ERA5 estimation, chronological forecasting, window selection, and spatial diagnostics. The current continuous-spring analysis uses `full_spring_backtest/` and `complete_data_review/`. |
| `v1/simulation/` | Tensor phase-transition simulations at lags 1 and 5. See the replication-count discrepancy below before running a paper-sized experiment. |
| `v4_realdata_ERA5/` | ERA5 download/conversion code, `+eastasia`, and frozen MATLAB dependencies used by `v6`. |
| `v2_rankestimator/`, `v3_rankestimator/` | Historical Log-ER experiment code and dependencies referenced by baseline checks. |
| `v2_HanCP/`, `v2_combineHanCPandRankestimator/`, `v3_combineHanCPandRankestimator/` | CP fitting and fixed-rank simulation sources, including the original sibling dependencies expected by `Setup_LogER_CP`. |
| `v5_realdata_ERA5/` | Historical ERA5 comparison code referenced by later analyses. |
| `figure_publication_tools/` | Simulation figure generation and formatting helpers. |

`docs/source_manifest.json` records the SHA-256 and size of each of the 798 original source files and 11 configuration files. These copied files retain their original contents. The repository-level README, requirements, and reproduction notes describe this source-only distribution.

## Requirements

- MATLAB; the original experiments used **R2026a**.
- A MATLAB-supported C compiler to build `goe_top2_mex.c` for the scientific self-test and the full simulation entry point. The generated MEX binary is intentionally excluded. The lower-level `erv6.goe_pool` function also contains an `eigs` fallback.
- Python **3.10 or newer** for orchestration, scoring, and plotting. Install the direct dependencies with `python3 -m pip install -r requirements.txt`.
- ERA5 acquisition additionally uses the packages in `requirements-era5.txt`, a Copernicus Climate Data Store account, and locally configured credentials. Credentials do not belong in this repository.
- Optional report rendering uses Poppler and suitable fonts. These utilities are unnecessary for the core ER3 estimator.

Dependency lists are not a frozen environment lockfile. The original source includes report-generation and historical audit scripts in addition to the numerical routines.

## Core ER3 interface

In MATLAB, start in the repository root and add only the required package directories:

```matlab
addpath('v6_rankestimator');
addpath(fullfile('v6_rankestimator', 'dependencies'));

% x contains descending, positive eigenvalue magnitudes at one spectral edge.
% xi is the calibrated lower-tail GOE threshold for the chosen T and alpha.
% rbar is the maximum candidate count; the last argument requests ER3.
[r, status, ratios] = er_branch(x, xi, rbar, 3);

% Y is d-by-(T+H), with the same observations used across all H lags.
[estimate, lagPath, spectra] = er_estimator(Y.' * Y, size(Y, 1), T, H, xi, 3);
```

`x`, `xi`, `rbar`, `Y`, `T`, and `H` in this API illustration must be supplied by the caller. For a runnable verification using synthetic inputs and no stored experiment results:

```bash
cd v6_rankestimator
matlab -batch "run_er_simulation('selftest')"
```

This builds the MEX and runs the existing scientific checks. It writes a local verification artifact under `validation/`, which Git ignores.

Do not recursively add every directory to MATLAB's path: several historical packages intentionally share names such as `+loger`, `+cpfm`, and `+logercp`. Use each experiment's setup function or a fresh MATLAB session.

## Reproduction status

This is an archive of the research source, **not a verified, single-command reproduction of every manuscript figure from an empty checkout**. Some original drivers replay or compare historical calibration pools, Gram matrices, fitted models, or CSV summaries. Those generated files are deliberately absent. Original local launch paths also remain in a small number of historical scripts.

Two points matter when comparing the source with the final manuscripts:

1. The manuscript phase-transition discussion states **500 replications**; the saved batch drivers in `v1/simulation/` specify **250**. Their parameterized simulation functions accept a replication count, but this archive does not establish which run generated the final manuscript images. The original drivers have not been silently changed.
2. `v6_realdata_ERA5/backtest/protocol.json` describes an earlier, incomplete-spring analysis. The current continuous-spring chronological splits are in `full_spring_backtest/protocol.json` and `complete_data_review/protocol.json`.

See [the paper-to-code map and execution dependencies](docs/REPRODUCIBILITY.md) before starting full simulations or downloading ERA5. The source functions and targeted scientific checks can be used independently of the historical experiment replay workflow.

For this source distribution, all 809 copied source/configuration files were checked against their original SHA-256 hashes, all 113 Python sources passed syntax parsing, and the existing MATLAB ER3 scientific self-test and 12 ERA5 centering checks passed in an isolated temporary copy. These checks do not constitute a full rerun of the paper's experiments. Their generated artifacts are not included.

## Keeping generated files local

`.gitignore` excludes result/cache/data folders and common numerical, plotting, manuscript, archive, credential, and binary formats. Preserve that separation when running the scripts. Only generated files that you explicitly review and intentionally choose to publish should ever be force-added.
