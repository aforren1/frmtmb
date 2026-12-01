#!/usr/bin/env bash
# Lane slopecenter, fix round 3: the second re-review's scripts on the
# lane build, two at a time, logs in dev/slopecenter-log/ tagged $1.
cd /c/Users/adf44/source/r/frmtmb-wt-slopecenter || exit 1
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
t=$1
"$R" dev/reviews/slopecenter-rr2-mfx3.R after > dev/slopecenter-log/rr2-mfx3-$t.log 2>&1 &
"$R" dev/reviews/slopecenter-rr2-mfx.R > dev/slopecenter-log/rr2-mfx-$t.log 2>&1
wait
"$R" dev/reviews/slopecenter-rr2-more.R after > dev/slopecenter-log/rr2-more-$t.log 2>&1 &
"$R" dev/reviews/slopecenter-rr2-readers.R dev/slopecenter-log/rr2-readers-$t.log > dev/slopecenter-log/rr2-readers-$t.out 2>&1
wait
echo RR2 DONE
