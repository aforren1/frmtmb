#!/usr/bin/env bash
# Lane flat, punch list: test-cert-flat.R under OpenBLAS with LAPACK
# (dev/ciharden-openblas.sh <ver> lapack, 0.3.26 and 0.3.32), one R
# process at a time. Writes dev/flat-out/ob<ver>-test2.log; final line
# "OPENBLAS TEST DONE".
cd /c/Users/adf44/source/r/frmtmb-wt-flat || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export OPENBLAS_NUM_THREADS=4
for ver in 0.3.26 0.3.32; do
  echo "== build $ver"
  bash dev/ciharden-openblas.sh "$ver" lapack 2>&1 | tail -8
  R="dev/ciharden-out/Rob$ver-lapack/bin/x64/Rscript.exe"
  [ -x "$R" ] || { echo "no $R"; continue; }
  NOT_CRAN=true "$R" dev/flat-test1.R > "dev/flat-out/ob$ver-test2.log" 2>&1
  echo "$ver test rc=$? $(grep -E '^file|^lib|frmtmb ' dev/flat-out/ob$ver-test2.log | tr '\n' ' ')"
done
echo "OPENBLAS TEST DONE"
