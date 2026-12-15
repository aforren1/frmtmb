#!/usr/bin/env bash
# One test file under an OpenBLAS copy of R (dev/ciharden-openblas.sh),
# LAPACK routed too, 4 threads, the lane library first.
# Usage: bash dev/certlow-one-ob.sh <0.3.26|0.3.32> <pkg> <file>
V="$1"; p="$2"; f="$3"
ROOT=C:/Users/adf44/source/r/frmtmb-wt-certlow
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true OPENBLAS_NUM_THREADS=4
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-certlow-lib"
exec "$ROOT/dev/ciharden-out/Rob$V-lapack/bin/x64/Rscript.exe" "$ROOT/dev/certlow-run-tests.R" "$p" "$f"
