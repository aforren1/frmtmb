#!/usr/bin/env bash
# Lane aldglobal2: the test files the change reaches most directly, lane
# then base (one file per process, two at a time).
#   bash dev/aldglobal2-key.sh <tag>
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal2
tag=${1:-key}
export NOT_CRAN=true
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-aldglobal2-lib;C:/Users/adf44/source/r/rellib-r27"
bash dev/release/run-par.sh aldglobal2-$tag-lane dev/aldglobal2-jobs-key.txt 2
export FRMTMB_RELLIB="C:/Users/adf44/source/r/rellib-r27"
bash dev/release/run-par.sh aldglobal2-$tag-base dev/aldglobal2-jobs-key.txt 2
echo "KEY DONE $tag"
