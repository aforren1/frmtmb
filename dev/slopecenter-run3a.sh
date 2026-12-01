#!/usr/bin/env bash
# Lane slopecenter, fix round 3: the readers' script and the profile.
cd /c/Users/adf44/source/r/frmtmb-wt-slopecenter || exit 1
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
"$R" dev/reviews/slopecenter-rr2-readers.R dev/slopecenter-log/rr2-readers-fix3d.log > dev/slopecenter-log/rr2-readers-fix3d.out 2>&1 &
"$R" dev/reviews/slopecenter-rr2-mfx.R > dev/slopecenter-log/rr2-mfx-fix3d.log 2>&1
wait
"$R" dev/reviews/slopecenter-rr2-mfx3.R after > dev/slopecenter-log/rr2-mfx3-fix3d.log 2>&1
"$R" dev/slopecenter-prof.R fix3d > dev/slopecenter-log/prof-fix3d.log 2>&1
echo RUN3A DONE
