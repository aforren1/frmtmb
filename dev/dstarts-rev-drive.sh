#!/bin/bash
# reviewer driver: two R jobs at once, each Rscript alone
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
cd /c/Users/adf44/source/r/frmtmb-wt-dstarts
R_PARALLEL_PORT=11871 "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/dstarts-rev-nest.R > dev/dstarts-rev-nest.log 2>&1 &
P1=$!
R_PARALLEL_PORT=11872 "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/dstarts-rev-elfquad.R > dev/dstarts-rev-elfquad.log 2>&1 &
P2=$!
wait $P1; wait $P2
echo "driver done"
