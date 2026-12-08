#!/usr/bin/env bash
# Lane gpdraw fix round, measurements on the fixed build: the review's
# renA (d1, d2), renA3 (d2) and closed (d1, d2) scripts, the new-level
# check, the review's timing at m 500, and the new test file on the base
# (rellib-r27) and with the joint draw switched off. Two R at once.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/gpdraw-out
R27=C:/Users/adf44/source/r/rellib-r27
( "$RS" dev/reviews/gpdraw-rv-renA.R lane d1 4000 > $O/fix1-renA-d1.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-renA3.R lane d2 2000 > $O/fix1-renA3-d2.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-closed.R lane d1 4000 > $O/fix1-closed-d1.txt 2>&1
  "$RS" dev/gpdraw-newlev.R lane d1 4000 > $O/fix1-newlev-d1.txt 2>&1
  FRMTMB_RELLIB="$R27" "$RS" dev/release/run-tests.R frmtmb tests/testthat/test-gp-draw-inner.R > $O/fix1-test-base.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-chol.R 2000 > $O/fix1-chol-2000.txt 2>&1 ) &
( "$RS" dev/reviews/gpdraw-rv-renA.R lane d2 4000 > $O/fix1-renA-d2.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-closed.R lane d2 4000 > $O/fix1-closed-d2.txt 2>&1
  "$RS" dev/gpdraw-newlev.R lane d2 4000 > $O/fix1-newlev-d2.txt 2>&1
  "$RS" dev/gpdraw-prefix-test.R > $O/fix1-test-prefix.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-time.R lane 500 50 > $O/fix1-time-500.txt 2>&1 ) &
wait
echo "MEASURE DONE"
