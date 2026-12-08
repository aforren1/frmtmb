#!/usr/bin/env bash
# Lane gpdraw driver 3: reinstall the lane build, then the new test file on
# both arms, the timing on both arms, the ulp perturbations (lane), and the
# two-field design d5 (lane).
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/gpdraw-out
LIB=C:/Users/adf44/source/r/wt-gpdraw-lib
R27=C:/Users/adf44/source/r/rellib-r27
bash dev/gpdraw-install.sh > $O/install2.txt 2>&1
tail -2 $O/install2.txt
T=tests/testthat/test-gp-draw-inner.R
( FRMTMB_RELLIB="$R27" "$RS" dev/release/run-tests.R frmtmb $T > $O/test-inner-base.txt 2>&1
  "$RS" dev/gpdraw-time.R base > $O/time-base.txt 2>&1
  "$RS" dev/gpdraw-ulp.R lane > $O/ulp-lane.txt 2>&1 ) &
( FRMTMB_RELLIB="$LIB;$R27" "$RS" dev/release/run-tests.R frmtmb $T > $O/test-inner-lane.txt 2>&1
  "$RS" dev/gpdraw-time.R lane > $O/time-lane.txt 2>&1
  "$RS" dev/gpdraw-probe.R lane d5 4000 > $O/probe-lane-d5-4000.txt 2>&1 ) &
wait
grep -h "^lib\|^RESULT\|^DETAIL" $O/test-inner-base.txt $O/test-inner-lane.txt
grep -h "^TIME" $O/time-*.txt
grep -h "^ULPSUM" $O/ulp-lane.txt
grep -h "^DRAW\|^PLAN" $O/probe-lane-d5-4000.txt
echo "DRV3 DONE"
