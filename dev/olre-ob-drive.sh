#!/usr/bin/env bash
# The new assertions under OpenBLAS 0.3.26 and 0.3.32 with LAPACK: the
# test-cert.R file and the 20 ulp draws of its new fixtures, one R
# process per job, the two BLAS builds at once.
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export OPENBLAS_NUM_THREADS=4 OLRE_ARM=after
W=C:/Users/adf44/source/r/frmtmb-wt-olre
cd "$W"
one() {
  local v="$1"
  local R="$W/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
  "$R" dev/olre-test1.R tests/testthat/test-cert.R > "dev/olre-ob$v-test-cert.log" 2>&1
  "$R" dev/olre-ulp-tests.R > "dev/olre-ob$v-ulp.log" 2>&1
}
one 0.3.26 &
one 0.3.32 &
wait
grep -h "RESULT\|ULPCOUNT\|^arm" dev/olre-ob0.3.26-*.log dev/olre-ob0.3.32-*.log
echo "OLRE-OB-DONE"
