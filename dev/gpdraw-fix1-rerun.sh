#!/usr/bin/env bash
# Lane gpdraw fix round: rerun the review's scripts for findings 1 and 3 on
# the lane build as it stands (before the fix). Two R at once.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/gpdraw-out
( "$RS" dev/reviews/gpdraw-rv-renA.R lane d1 4000 > $O/rv-renA-pre-d1.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-renA3.R lane d2 2000 > $O/rv-renA3-pre-d2.txt 2>&1 ) &
( "$RS" dev/reviews/gpdraw-rv-renA.R lane d2 4000 > $O/rv-renA-pre-d2.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-closed.R lane d2 4000 > $O/rv-closed-pre-d2.txt 2>&1 ) &
wait
echo "RERUN DONE"
