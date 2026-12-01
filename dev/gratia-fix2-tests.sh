#!/usr/bin/env bash
# Lane gratia, fix round 2: test-curve-gratia.R once, on the lane
# library with gratia 0.12.1.
set -u
W=C:/Users/adf44/source/r/frmtmb-wt-gratia
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-gratia-lib
"$RS" $W/dev/gratia-run-tests.R frmtmb $W/tests/testthat/test-curve-gratia.R \
  > $W/dev/gratia-out/fix2-gratia-0121.txt 2>&1
grep -a -E "^(lib|DETAIL (FAIL|ERROR|WARN)|RESULT)" \
  $W/dev/gratia-out/fix2-gratia-0121.txt
