#!/usr/bin/env bash
# Lane aldglobal: test files under an OpenBLAS LAPACK copy of R (built by
# dev/ciharden-openblas.sh <version> lapack), two at a time, the lane's
# core first.
#   bash dev/aldglobal-ob.sh <version> <file> ...
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-aldglobal
cd "$ROOT"
VER="$1"; shift
RS="$ROOT/dev/ciharden-out/Rob$VER-lapack/bin/x64/Rscript.exe"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export NOT_CRAN=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-aldglobal-lib
mkdir -p dev/aldglobal-out
for f in "$@"; do
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
  ( "$RS" dev/release/run-tests.R frmtmb "tests/testthat/$f" > "dev/aldglobal-out/ob$VER-$f.txt" 2>&1 ) &
done
wait
for f in "$@"; do grep -a "^RESULT" "dev/aldglobal-out/ob$VER-$f.txt" || echo "NO RESULT $f"; done
