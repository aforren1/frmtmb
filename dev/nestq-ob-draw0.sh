#!/bin/sh
# Lane nestq: build R with OpenBLAS 0.3.26 + LAPACK, run the unskipped
# draw-0 test with it, remove dev/ciharden-out. Log dev/nestq-ob-draw0.log
cd /c/Users/adf44/source/r/frmtmb-wt-nestq || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
t0=$(date +%s)
bash dev/ciharden-openblas.sh 0.3.26 lapack > dev/nestq-ob-draw0-build.log 2>&1
echo "build exit $? after $(( $(date +%s) - t0 )) s" > dev/nestq-ob-draw0.log
OPENBLAS_NUM_THREADS=4 NESTQ_LIB=C:/Users/adf44/source/r/wt-nestq-lib \
  dev/ciharden-out/Rob0.3.26-lapack/bin/x64/Rscript.exe dev/nestq-testfile.R frmtmb \
  tests/testthat/test-quadrature-nested.R "a restart off alpha = 0 reports the nested rule anchored there" >> dev/nestq-ob-draw0.log 2>&1
echo "total $(( $(date +%s) - t0 )) s" >> dev/nestq-ob-draw0.log
grep -a "dgemm\|La_\|R:" dev/nestq-ob-draw0-build.log | head -4 >> dev/nestq-ob-draw0.log
rm -rf dev/ciharden-out
echo "exit" >> dev/nestq-ob-draw0.log
