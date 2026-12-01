#!/usr/bin/env bash
# Short check 3 of lane quadanchor: one R process, reference BLAS.
#   bash quadanchor-review-run.sh <log> <script> [args...]
# Log lands in dev/reviews/quadanchor-short3-log/<log>.txt.
set -u
LOG="$1"; shift
WT=/c/Users/adf44/source/r/frmtmb-wt-quadanchor
cd "$WT/dev/reviews"
PATH=$(printf '%s' "$PATH" | tr ':' '\n' | grep -vi rtools | paste -sd:)
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_STAN_CACHE=$WT/dev/stan-cache
mkdir -p quadanchor-short3-log
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$@" > "quadanchor-short3-log/$LOG.txt" 2>&1
echo "exit $?" >> "quadanchor-short3-log/$LOG.txt"
