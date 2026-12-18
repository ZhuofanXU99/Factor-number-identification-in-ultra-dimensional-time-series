# ER3 and Chang et al. (2026) log-ER

This directory reproduces the paired simulation designs in Tables 2 and 3. The MATLAB driver uses the repository's [ER3 estimator](../rankestimator/er_estimator.m) with 24 lags, run length 3, candidate bound 8, pairing tolerance 0.10 and alpha 0.005. Chang's log-ER has a separate implementation from the earlier bilateral selector in `rankestimator/`.

| MATLAB suite | Manuscript | Jobs per replication | Replications | Estimation |
| --- | --- | ---: | ---: | --- |
| `ultra` | Table 2, G1–G4 | 20 | 50 | MATLAB ER3 and R log-ER with random projection and DPI |
| `extreme` | Table 2, G5–G6 | 3 pairs | 50 | Joint MATLAB implementation with a fixed projection |
| `high` | Table 3 | 24 | 100 | Chang's matrix simulation in R and ER3 on the same observations in MATLAB |

## Setup

Start in this directory in a fresh session. The comparison was developed on Linux with MATLAB R2026a and R 4.3.3. MATLAB needs a C compiler for the GOE MEX. The R bridge uses Bash, `Rscript` on `PATH`, and a C++ toolchain for Rcpp. Python 3.10+ uses only the standard library for downloading dependencies. The `extreme` suite needs only MATLAB and the C compiler.

```bash
cd rankestimator_compare
python3 fetch_sources.py
Rscript --vanilla -e 'install.packages(c("MASS","tensor","rTensor","Rcpp","RcppEigen","QZ","jointDiag"), repos="https://cloud.r-project.org")'
matlab -singleCompThread -batch "check_comparison"
```

Install missing R packages in a writable R library. Reference versions were MASS 7.3-60.0.1, tensor 1.5.1, rTensor 1.4.9, Rcpp 1.1.0, RcppEigen 0.3.4.0.2, QZ 0.2-4 and jointDiag 0.4. Use compatible archived packages on older R releases. `fetch_sources.py` verifies each file by SHA-256, including on subsequent invocations. Run it once before launching workers. It leaves the upstream code in the ignored `vendor/` directory.

The check verifies the design grid, the Gram reconstruction, a dense reference for the G5/G6 streaming implementation, and a paired high-dimensional draw. Use `check_comparison(false)` to run only the MATLAB checks. The first call builds and caches GOE cutoffs. No prior simulations, fitted models or saved calibration pools are needed.

## Run

```matlab
% From rankestimator_compare/ in MATLAB
comparison_design('ultra')          % inspect cell IDs
run_comparison('high',1,1)          % one paired draw
run_comparison('extreme',1,1)       % one paired G5/G6 job
run_comparison('ultra',1,1)         % one G1 job, size 1
summarize_comparison('ultra',true)  % partial output

% All cells and replications, with automatic resume
run_comparison()
summarize_comparison('ultra')
summarize_comparison('extreme')
summarize_comparison('high')
```

`run_comparison(suite,reps,ids)` accepts vectors of replication numbers and design IDs. Empty or omitted vectors select the complete range. For example, `run_comparison('high',1:10,[1 2])` runs the first ten replications at both sample sizes in the first matrix design. Each completed job is saved atomically under `results/<suite>/`. Use disjoint ranges for parallel workers. First run `check_comparison` and `calibrate_comparison` once to prepare all shared caches. Use a fresh output directory if changing the design or numerical environment.

Size 2 in `ultra` is computationally expensive. Its observation matrix alone occupies about 7.9 GiB. Budget at least 32 GiB of available RAM per size-2 job initially and monitor actual memory before adding workers. The MATLAB/R bridge also needs writable temporary storage under `.runtime/`.

### Optional parallel kernels

On Linux with GNU OpenMP and a single-threaded BLAS in R, set `CHANG_FAST=1` before launching MATLAB. Size 1 uses the ordered ten-lag kernel and parallel mode eigendecompositions. Size 2 uses two forked R workers for fixed-rank candidate fits. The parent generates the projections and scores the returned loadings in their original order. Run the check once to compile the optional kernels before starting concurrent jobs.

```bash
export CHANG_FAST=1
matlab -batch "check_comparison"
matlab -batch "run_comparison('ultra',1,[1 5])"
```

Unset `CHANG_FAST` to use the serial R path. Both paths omit the original machine-specific scheduler. Wall times vary with hardware, software, cache state and concurrency. Floating-point differences can affect projection choices or DPI stopping. Run comparison variants in separate checkouts to avoid reusing completed checkpoints.

## Sampling and estimation

- **Calibration.** `calibrate_comparison.m` uses the 500th order statistic of 99,999 GOE ratios, in batches of 1,000 with a shorter last batch. The seed base is 860000000 for T = 160, 320 and 710000000 for T = 376, 776. MATLAB regenerates these inputs on demand.
- **G1–G4.** Sizes 1 and 2 use dimensions 40 by 80 by 120 and 80 by 160 by 240, respectively, with n = T + 24. Both cases use independent factors. Case 1 at size 1 also uses rho = 0.75. The seed key is `1000000*sizeId + 10000*caseId + rep`. The two dense and two sparse designs share latent draws. G3 and G4 use a common support of ceil(sqrt(mode size)) rows per mode. G2 and G4 mix the QR columns to give within-mode inner products of 0.60. `study_sample.m` and `sample_signal.m` specify strengths, AR coefficients, random streams and the symmetric factor mixing matrix.
- **G1–G4 log-ER.** The R seed is the sample key plus 114000000. After reconstructing observations, the driver checks the relative time-Gram error against 1e-10. Size 1 transfers the array to R. Size 2 keeps it in MATLAB and serves observed-data contractions to R. Both retain the projection selection, default tuning and the DPI-dependent outer loop. The rank-only return skips the subsequent competing estimators. The smaller Gram eigensystem gives the leading right vectors of the stacked lag matrices.
- **G5–G6.** In Case 1, both sizes use independent factors and size 1 also uses rho = 0.75. Each mode has three active rows sampled within a prespecified box. The fixed projection sums the entire box, scaled by 12 divided by the square root of its volume. The estimator receives no active row indices. `private/design_t3.m` gives the population calculations, threshold and ridge. `private/onepair.m` streams all coordinates once per pair. `private/t3rank.m` applies log-ER to the thresholded lag covariances. This variant uses the same tuning for independent and correlated factors.
- **Matrix designs.** `chang_settings()` in `R/chang_estimate.R` orders the 24 cells of Table 1 of Chang et al. by rho, phi, sparsity and n. For replication b the seed is `123456 + (cell - 1)*2000 + b`. Retaining the original stride selects the first 100 draws per cell. The R fit immediately follows data generation without reseeding. MATLAB reads the identical 20 by 20 observations in column-major order with time in columns.

## Summaries

`summarize_comparison` checks job identities and completeness before writing `summary.csv` and `draws.csv` locally. Partial summaries use a separate `partial_` prefix. Rank frequencies and correct selections are percentages. ER3 targets the strong count (two in Case 2, three elsewhere), and log-ER targets structural rank three. If a requested loading rank exceeds the smallest mode size, the job records a failure and counts it as a miss. Other runtime errors stop the job for retry. Only returned estimates contribute to per-method times.

The Table 2 summaries use maximum ER3 time and median log-ER time for G1–G4. The two G5/G6 rows share one joint wall time per replication. Count each pair once when pooling timings. Table 3 uses medians for both methods. All times are in seconds. `erPairedCorrect` counts correct ER3 decisions made by the pairing rule before terminal aggregation.

## Sources

The upstream reference is [Chang et al. (2026), arXiv:2606.08560v1](https://arxiv.org/abs/2606.08560v1). The two source snapshots used for the comparison are [CPTensorTimeSeries](https://github.com/JinyuanChang-Lab/CPTensorTimeSeries/tree/82890dc4bf8802cc7a8dcdac409107b6149eaa08) and [HDTSA](https://github.com/cran/HDTSA/tree/c2a0acf061a398a94365b93470ca1ce530f27d50). These pins identify the reproduction environment. The original authors' exact build environment is unknown. The loader uses MatMult from HDTSA 1.0.6-2 when available and otherwise compiles the pinned PCAtools.cpp. The R adaptations of the upstream code are distributed under [GPL-3](R/LICENSE).
