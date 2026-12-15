#!/usr/bin/env bash
# Run one core test file on the review lib ("after") or rellib-r31 ("base").
#   bash dev/runoff-rev-tests.sh <after|base> <file> <log>
WT=C:/Users/adf44/source/r/frmtmb-wt-runoff
cd "$WT" || exit 1
export NOT_CRAN=true
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
lib=base
[ "$1" = after ] && lib=C:/Users/adf44/source/r/wt-runoff-rev-lib
bash dev/fitcorpus/rscript.sh dev/runoff-rev-run1.R "$lib" frmtmb "tests/testthat/$2" > "$3" 2>&1
echo "EXIT $?" >> "$3"
