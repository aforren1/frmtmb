#!/usr/bin/env bash
# Lane gratia, fix round 1: the gratia-reading test files and
# test-codemeta.R, one file per R process, two at a time, on the lane
# library; test-curve-gratia.R also against gratia 0.11.2.
set -u
W=C:/Users/adf44/source/r/frmtmb-wt-gratia
T=$W/tests/testthat
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-gratia-lib
O=$W/dev/gratia-out
run() { # tag package file gratia-lib
  GRATIA_EXTRA_LIB="$4" "$RS" $W/dev/gratia-run-tests.R "$2" "$3" \
    > "$O/fix1-$1.txt" 2>&1
}
run gratia-0121 frmtmb $T/test-curve-gratia.R "" &
run gratia-0112 frmtmb $T/test-curve-gratia.R "$W/dev/gratia-0112-lib" &
wait
run difference-0121 frmtmb $T/test-curve-difference.R "" &
run difference-0112 frmtmb $T/test-curve-difference.R "$W/dev/gratia-0112-lib" &
wait
run deriv-0121 frmtmb $T/test-curve-deriv.R "" &
run codemeta-0121 frmtmb $T/test-codemeta.R "" &
wait
run collision-0121 frmtmb.sample \
  $W/extensions/frmtmb.sample/tests/testthat/test-generic-collision.R "" &
wait
for f in "$O"/fix1-*.txt; do
  echo "-- $(basename "$f" .txt)"
  grep -a -E "^(lib|DETAIL (FAIL|ERROR|WARN)|RESULT)" "$f"
done
