#!/usr/bin/env bash
# The changed test files on the base build (before) and on the lane's
# (after), two R processes at a time.
cd "$(dirname "$0")/.." || exit 1
export NOT_CRAN=true
FRMTMB_RELLIB="C:/Users/adf44/source/r/rellib-r27" bash dev/silent3-par.sh pins-before dev/silent3-jobs-new.txt 2
FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-silent3-lib;C:/Users/adf44/source/r/rellib-r27" bash dev/silent3-par.sh pins-after dev/silent3-jobs-new.txt 2
echo "PINS DONE"
