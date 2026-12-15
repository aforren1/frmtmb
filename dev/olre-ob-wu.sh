#!/usr/bin/env bash
# test-weights-unbounded.R (its olre pin changed by the weights-sum rule)
# under OpenBLAS 0.3.26 and 0.3.32 with LAPACK, one R process each.
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export OPENBLAS_NUM_THREADS=4 OLRE_ARM=after NOT_CRAN=true
W=C:/Users/adf44/source/r/frmtmb-wt-olre
cd "$W"
one() {
  local R="$W/dev/ciharden-out/Rob$1-lapack/bin/x64/Rscript.exe"
  "$R" dev/olre-test1.R tests/testthat/test-weights-unbounded.R > "dev/olre-ob$1-wu-test.log" 2>&1
}
one 0.3.26 &
one 0.3.32 &
wait
grep -h "BLAS in use\|RESULT\|FAILED" dev/olre-ob0.3.26-wu-test.log dev/olre-ob0.3.32-wu-test.log
echo "OLRE-OB-WU-DONE"
