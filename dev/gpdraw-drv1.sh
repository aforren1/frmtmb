#!/usr/bin/env bash
# Lane gpdraw driver 1: the d1 fixture at 16000 draws (lane), and the
# poisson field at 60 and 200 positions on both arms; two R at a time.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/gpdraw-out
( "$RS" dev/gpdraw-probe.R lane d1 16000 > $O/probe-lane-d1-16000.txt 2>&1
  "$RS" dev/gpdraw-pois.R base 60 > $O/pois-base-60.txt 2>&1
  "$RS" dev/gpdraw-pois.R base 200 > $O/pois-base-200.txt 2>&1 ) &
( "$RS" dev/gpdraw-pois.R lane 60 > $O/pois-lane-60.txt 2>&1
  "$RS" dev/gpdraw-pois.R lane 200 > $O/pois-lane-200.txt 2>&1 ) &
wait
grep -h "^DRAW\|^POIS\|^FIT\|^PLAN" $O/probe-lane-d1-16000.txt $O/pois-*.txt
echo "DRV1 DONE"
