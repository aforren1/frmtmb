#!/usr/bin/env bash
# Lane slopecenter, fix round 4: the third re-review's scripts on the
# build, one R process at a time (the cost runs alone).
# Usage: bash dev/slopecenter-run4a.sh <tag>
cd /c/Users/adf44/source/r/frmtmb-wt-slopecenter || exit 1
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
L=dev/slopecenter-log
"$R" dev/reviews/slopecenter-rr3-cost.R before > $L/rr3-cost-before-$1.log 2>&1
"$R" dev/reviews/slopecenter-rr3-cost.R after > $L/rr3-cost-after-$1.log 2>&1
"$R" dev/reviews/slopecenter-rr3-mfx.R > $L/rr3-mfx-$1.log 2>&1
for p in A B C; do
  "$R" dev/reviews/slopecenter-rr3-acc.R $p > $L/rr3-acc-$p-$1.log 2>&1
done
"$R" dev/slopecenter-g2reml.R > $L/g2reml-$1.log 2>&1
echo RUN4A DONE
