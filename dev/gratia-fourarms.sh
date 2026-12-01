#!/usr/bin/env bash
# Lane gratia: the old and the new test-curve-gratia.R, each against
# gratia 0.11.2 and 0.12.1, two R processes at a time. "old" runs on
# rellib-r23 (0.84.0); "new" on the lane library.
set -u
W=C:/Users/adf44/source/r/frmtmb-wt-gratia
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
G0112=$W/dev/gratia-0112-lib
O=$W/dev/gratia-out
run() { # tag test gratia-lib frmtmb-lib
  GRATIA_EXTRA_LIB="$3" FRMTMB_RELLIB="$4" "$RS" $W/dev/gratia-run-tests.R \
    frmtmb "$2" > "$O/four-$1.txt" 2>&1
}
run old-0121 $W/dev/gratia-tests/test-curve-gratia-old.R "" "" &
run old-0112 $W/dev/gratia-tests/test-curve-gratia-old.R "$G0112" "" &
wait
run new-0121 $W/dev/gratia-tests/test-curve-gratia-new.R "" C:/Users/adf44/source/r/wt-gratia-lib &
run new-0112 $W/dev/gratia-tests/test-curve-gratia-new.R "$G0112" C:/Users/adf44/source/r/wt-gratia-lib &
wait
