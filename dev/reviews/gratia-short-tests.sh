#!/usr/bin/env bash
# Reviewer: the lane's test files on gratia 0.12.1 and 0.11.2, one R process at a time.
set -u
W=C:/Users/adf44/source/r/frmtmb-wt-gratia
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export NOT_CRAN=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-gratia-lib
O=$W/dev/reviews/gratia-short-tests.txt
: > "$O"
T=$W/tests/testthat
for f in test-curve-gratia.R test-curve-difference.R test-curve-deriv.R test-codemeta.R; do
  echo "-- 0121 $f" >> "$O"
  GRATIA_EXTRA_LIB="" "$RS" $W/dev/gratia-run-tests.R frmtmb $T/$f 2>&1 | grep -E "^(lib|RESULT|DETAIL)" >> "$O"
done
for f in test-curve-gratia.R test-curve-difference.R; do
  echo "-- 0112 $f" >> "$O"
  GRATIA_EXTRA_LIB=$W/dev/gratia-rev-lib "$RS" $W/dev/gratia-run-tests.R frmtmb $T/$f 2>&1 | grep -E "^(lib|RESULT|DETAIL)" >> "$O"
done
