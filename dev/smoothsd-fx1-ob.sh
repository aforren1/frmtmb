#!/bin/bash
# Lane smoothsd, fix round 1: the changed and nearest test files and the
# rounding script under one OpenBLAS copy of R (dev/ciharden-openblas.sh),
# two R processes at a time, into dev/smoothsd-out/<tag>-ob<ver>-*.txt
# (SMOOTHSD_OBTAG, default fx1).
# Usage: bash dev/smoothsd-fx1-ob.sh <version>
v=$1
cd /c/Users/adf44/source/r/frmtmb-wt-smoothsd
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true OPENBLAS_NUM_THREADS=4
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-smoothsd-lib
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
RO=dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe
o=dev/smoothsd-out/${SMOOTHSD_OBTAG:-fx1}-ob$v
run2() {
  $RO dev/release/run-tests.R frmtmb tests/testthat/$1.R > $o-$1.txt 2>&1 &
  $RO dev/release/run-tests.R frmtmb tests/testthat/$2.R > $o-$2.txt 2>&1
  wait
}
run2 test-smooth-sd-refit test-se-check
run2 test-se-tier test-se-conv
run2 test-sandwich test-smooths
$RO dev/smoothsd-ulp2.R 0:20 2>&1 | grep -v "Gu & W" > $o-ulp2.txt &
$RO dev/smoothsd-ulp.R 0:20 2>&1 | grep -v "Gu & W" > $o-ulp.txt
wait
