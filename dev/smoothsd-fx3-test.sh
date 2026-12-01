#!/bin/bash
# Lane smoothsd, fix round 3: test-smooth-sd-refit.R on the lane's
# library, one process, into dev/smoothsd-out/<out>.
# Usage: bash dev/smoothsd-fx3-test.sh <out>
cd /c/Users/adf44/source/r/frmtmb-wt-smoothsd
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-smoothsd-lib
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/release/run-tests.R frmtmb \
  tests/testthat/test-smooth-sd-refit.R > dev/smoothsd-out/$1 2>&1
