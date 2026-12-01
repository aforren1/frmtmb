#!/usr/bin/env bash
# Lane slopecenter, fix round 4: every suite in one session each, three
# orders, on build r4, 2 at a time, against the lane library. Ends with
# the line "SLOPECENTER-SESSIONS4 DONE".
# Usage: bash dev/slopecenter-sessions4.sh
cd /c/Users/adf44/source/r/frmtmb-wt-slopecenter || exit 1
export PATH="$PATH:/c/Program Files/R/R-4.6.1/bin:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-slopecenter-lib
rm -rf dev/release/slopecenter-sessions-sessions dev/release/slopecenter-sessions.log
bash dev/release/run-sessions.sh slopecenter-sessions 2
echo "SLOPECENTER-SESSIONS4 DONE"
