#!/usr/bin/env bash
# Reviewer, fix round 1: test-curve-gratia.R on both gratia versions, one process at a time.
set -u
W=C:/Users/adf44/source/r/frmtmb-wt-gratia
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-gratia-lib
O=$W/dev/reviews/gratia-short2-tests.txt
: > "$O"
T=$W/tests/testthat/test-curve-gratia.R
echo "-- 0121 NOT_CRAN=true" >> "$O"
NOT_CRAN=true GRATIA_EXTRA_LIB="" "$RS" $W/dev/gratia-run-tests.R frmtmb $T 2>&1 | grep -E "^(lib|RESULT|DETAIL)" >> "$O"
echo "-- 0112 NOT_CRAN=true" >> "$O"
NOT_CRAN=true GRATIA_EXTRA_LIB=$W/dev/gratia-rev-lib "$RS" $W/dev/gratia-run-tests.R frmtmb $T 2>&1 | grep -E "^(lib|RESULT|DETAIL)" >> "$O"
echo "-- 0121 NOT_CRAN=false" >> "$O"
NOT_CRAN=false GRATIA_EXTRA_LIB="" "$RS" $W/dev/gratia-run-tests.R frmtmb $T 2>&1 | grep -E "^(lib|RESULT|DETAIL)" >> "$O"
