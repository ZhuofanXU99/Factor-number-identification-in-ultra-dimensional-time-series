# Paper-to-code map and execution dependencies

This archive contains `simulation/`, `rankestimator/`, `rankestimator_compare/`, `combineHanCPandRankestimator/`, and `realdata_ERA5/`. References between these retained directories use their current names. Historical external project references remain visible in the code, but their source trees are not included.

## Manuscript map

The rank comparison entries follow the revised manuscript. The manuscripts and their results are excluded from the repository.

| Manuscript material | Relevant retained source | Scope |
| --- | --- | --- |
| Main Figure 1 and Supplement E | `simulation/Phase_Transition_CPTensor.m`, `Phase_Transition_CPTensor_LagH.m`, and batch drivers | Simulation functions are present. Saved drivers use 250 repetitions, while the manuscript states 500; provenance of the final images remains to be reconciled. |
| Main Figures 2–3 | Exact rendering entry points were not identified | These conceptual-figure scripts are not claimed to be included. |
| Tables 1–2 and Supplement F.7 | [`rankestimator_compare/`](rankestimator_compare/README.md), suites `ultra` and `extreme` | CP tensor designs, shared samples, ER3, Chang log-ER, G5/G6 population checks and rank frequencies. |
| Table 3 and Supplement F.7 | `rankestimator_compare/`, suite `high` | The 24 matrix designs use 100 draws per cell and preserve the original RNG stride. |
| Earlier ER simulations and supplemental calibration comparisons | `rankestimator/+erv6/config.m`, `er_branch.m`, `scan_method.m`, workers and collectors | Estimation, calibration, simulation, and aggregation source present; historical replay requires external inputs. |
| Main Figure 4, losses across fitted ranks | Frozen CP fitting routines in the retained dependency folders | Original fixed-rank experiment drivers and publication plotting helpers belong to historical projects outside this distribution. |
| Main Figure 5 and supplementary CP comparisons | `combineHanCPandRankestimator/Run_ER3_HanCP.m`, `Audit_ER3_HanCP_Refit.m`, `Plot_Figure4_ER3.m`; `rankestimator/` for alpha comparisons | The historical Figure 4 filename corresponds to current main Figure 5. The main driver reads earlier same-sample fixed-rank fits and calibration. |
| Section 4, chronological splits and forecasts | `realdata_ERA5/full_spring_backtest/`, `complete_data_review/` | Analysis and design configurations present; historical ERA5 preprocessing/numerical dependencies, input data, and outputs are external. |
| Main Figure 6 | `realdata_ERA5/paper_handoff_20261104/scripts/make_paper_figures.py` | Rendering source present; Natural Earth geometry and plotting inputs are excluded. |
| Main Figures 7–9 and Supplement G diagnostics | `realdata_ERA5/complete_data_review/scripts/` and `paper_handoff_20261104/scripts/` | Analysis and rendering source present; score tables, model files, and spatial arrays must be supplied or regenerated. |
| Supplement G.3, residual projection and centering | `realdata_ERA5/paper_handoff_20261104/provenance/source_code/+eastasia/` and `scripts/verify_er3_centering.m` | Archived centering implementation and an existing standalone algebra check are present. |

## External dependencies of full workflows

- For the paired comparisons, follow the [comparison instructions](rankestimator_compare/README.md). The driver rebuilds the GOE cutoffs with `erv6.goe_pool` and uses `er_estimator` directly. It bypasses the historical simulation workers and their archived inputs.

- `rankestimator/+erv6/config.m` references `v2_rankestimator/loger_project/results/paper_codex_v1` and `v2_combineHanCPandRankestimator/loger_cp_joint/results/uhd_positive_ar`. These historical projects and results are outside the repository. The main worker uses them for baseline assertions; CP replay also reads earlier fixed-rank fits.
- `rankestimator/Run_V6_Collect.m` and reporting steps read generated calibration inputs and job outputs. The scientific self-test does not need those historical files. The original `run_er_simulation('smoke')` does compare against legacy bundles, so it is not a clean-checkout smoke test.
- `combineHanCPandRankestimator/prepare_inputs.py` copies prior calibration pools, job bundles, and CSV references into `inputs/`. It also refers to an old manuscript PDF. These historical inputs are excluded; the script is not a complete installation procedure for a new checkout.
- Several ERA5 setup scripts reference the external `v4_realdata_ERA5` project and some comparisons reference `v5_realdata_ERA5`. Their source trees, time indices, fields, preprocessed blocks, and model caches are not included. The archived centering routines do not replace the entire original preprocessing pipeline.
- The original `backtest/` protocol starts spring on April 1. For the current paper, use the continuous March–May design described in `full_spring_backtest/` and `complete_data_review/`.
- Historical launch scripts may include local MATLAB or project paths. Report scripts may require fonts, earlier provenance records, or rendered files. Adapt these execution paths and provide the necessary inputs before using those workflows.

## ERA5 inputs

The manuscript uses hourly pressure-level temperature in kelvin over 15–55 degrees north and 70–140 degrees east at 0.25-degree spacing, at 100, 125, 150, 175, 200, 225, 250, 300, 350, 400, 450, and 500 hPa. The main continuous period is March 2025 through February 2026. Some historical diagnostics additionally use March–April 2026.

Request/conversion snapshots are in `realdata_ERA5/paper_handoff_20261104/provenance/source_code/`. The full historical acquisition pipeline is external. CDS credentials and all downloaded fields are excluded.

## Existing standalone checks

From `rankestimator/`:

```bash
matlab -batch "run_er_simulation('selftest')"
```

This checks branch logic, lag pairing, Gram scaling, GOE eigenvalues/distributions, and Wishart sampling with synthetic inputs.

From `realdata_ERA5/paper_handoff_20261104/`, in a fresh MATLAB session:

```bash
matlab -batch "if ~exist('check','dir'), mkdir('check'); end; addpath('scripts'); verify_er3_centering"
```

This checks residual projection, noise scaling, basis-rotation invariance, and continuous/gapped lag indexing. It does not refit ERA5. Both checks passed on isolated source copies before the directory reorganization; the reorganization changes directory references and publication scope, not numerical formulas. It has not been treated as a rerun of the manuscript experiments.

## File provenance

The root `source_manifest.json` lists 345 source files and 10 configuration files. Each record contains the current relative path, size and SHA-256. Archived sources also have an original project path and hash. For the comparison code, `provenance` distinguishes adaptations from newly written drivers with no archived original. A merged file may list `additional_sources`. Generated experimental data and results are absent from this manifest and repository.
