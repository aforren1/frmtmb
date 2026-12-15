#!/usr/bin/env bash
# OpenBLAS 0.3.26 and 0.3.32 with LAPACK: the three changed test files on
# the lane build, one R process at a time. Final line "RUNOFF OB DONE".
cd /c/Users/adf44/source/r/frmtmb-wt-runoff || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export OPENBLAS_NUM_THREADS=4 NOT_CRAN=true ROUND_BASE=C:/Users/adf44/source/r/rellib-r31
mkdir -p dev/runoff-tests
LIB=C:/Users/adf44/source/r/wt-runoff-lib
for ver in 0.3.26 0.3.32; do
  echo "== build $ver"
  bash dev/ciharden-openblas.sh "$ver" lapack 2>&1 | tail -8
  R="dev/ciharden-out/Rob$ver-lapack/bin/x64/Rscript.exe"
  [ -x "$R" ] || { echo "no $R"; continue; }
  for f in test-ordinal-disc-thres.R test-ordbeta.R test-se-limit.R; do
    lg="dev/runoff-tests/ob$ver-${f%.R}.log"
    "$R" dev/runoff-ob1.R "$LIB" frmtmb "tests/testthat/$f" > "$lg" 2>&1
    echo "$ver $(grep -E '^RTMB|^blas|^RESULT' "$lg" | tr '\n' ' ')"
  done
done
echo "RUNOFF OB DONE"
