#!/usr/bin/env bash
set -eu
root="$1"
work="$2"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# The size-2 MATLAB process answers contraction requests while R runs.
if [[ "$3" == proxy ]]; then
    trap 'echo "$?" > "$work/exit.tmp" && mv "$work/exit.tmp" "$work/exit.txt"' EXIT
fi
Rscript --vanilla "$root/R/run_fit.R" "$@"
