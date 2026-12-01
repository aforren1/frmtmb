#!/usr/bin/env bash
# Lane quadanchor: run one R script under a given R build.
#   bash dev/quadanchor-run.sh <ref|0.3.26|0.3.32> <log> <script> [args...]
# The log lands in dev/quadanchor-log/<log>.txt; the exit code is appended.
# OpenBLAS builds come from dev/ciharden-openblas.sh <ver> lapack.
set -u
VER="$1"; LOG="$2"; shift 2
WT=/c/Users/adf44/source/r/frmtmb-wt-quadanchor
cd "$WT"
PATH=$(printf '%s' "$PATH" | tr ':' '\n' | grep -vi rtools | paste -sd:)
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true OPENBLAS_NUM_THREADS=4
export FRMTMB_STAN_CACHE=$WT/dev/stan-cache
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
unset OPENBLAS_CORETYPE
mkdir -p dev/quadanchor-log
if [ "$VER" = ref ]; then
  R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
else
  R="dev/ciharden-out/Rob$VER-lapack/bin/Rscript.exe"
fi
"$R" "$@" > "dev/quadanchor-log/$LOG.txt" 2>&1
echo "exit $?" >> "dev/quadanchor-log/$LOG.txt"
