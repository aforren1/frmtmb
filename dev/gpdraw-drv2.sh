#!/usr/bin/env bash
# Lane gpdraw driver 2: the poisson field at 60 positions with 4000 draws
# (lane), beside the importance-weighted reference at 200 positions.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/gpdraw-out
"$RS" dev/gpdraw-pois.R lane 60 4000 > $O/pois-lane-60-4000.txt 2>&1 &
"$RS" dev/gpdraw-isref.R lane 200 1000 20 > $O/isref-200.txt 2>&1 &
wait
grep -h "^POIS\|^ISREF" $O/pois-lane-60-4000.txt $O/isref-200.txt
echo "DRV2 DONE"
