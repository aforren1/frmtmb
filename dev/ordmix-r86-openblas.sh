#!/usr/bin/env bash
# Lane ordmix: the lane's numerical test files under R with OpenBLAS BLAS
# and LAPACK (dev/ciharden-openblas.sh <ver> lapack builds it), one file
# per process, one at a time (the core suite runs beside it), through
# dev/release/run-tests.R with the lane library first.
#   bash dev/ordmix-r86-openblas.sh <ver>
# Output: dev/ordmix-r86-out/ob<ver>-<file>.txt
set -u
VER="$1"
WT=/c/Users/adf44/source/r/frmtmb-wt-ordmix
RS="$WT/dev/ciharden-out/Rob$VER-lapack/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export OPENBLAS_NUM_THREADS=4 NOT_CRAN=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-ordmix-lib
export FRMTMB_STAN_CACHE="$WT/dev/stan-cache"
cd "$WT" || exit 1
for f in test-ordinal-mixture test-mixture-starts test-weights-constant \
         test-se-check test-optrap test-optima; do
  while [ "$(jobs -rp | wc -l)" -ge 1 ]; do sleep 2; done
  ( "$RS" dev/release/run-tests.R frmtmb "tests/testthat/$f.R" \
      > "dev/ordmix-r86-out/ob$VER-$f.txt" 2>&1 ) &
done
wait
grep -h "RESULT\|^lib:" dev/ordmix-r86-out/ob"$VER"-*.txt
