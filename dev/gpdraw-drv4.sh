#!/usr/bin/env bash
# Lane gpdraw driver 4: the poisson fields' P(Y <= q | mu) spread, the
# importance-weighted reference (60 positions 4000 draws, 200 positions
# 2000 draws, K 20) and predict() on both arms at 4000 draws. Two R at once.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/gpdraw-out
( "$RS" dev/gpdraw-isref.R lane 60 4000 20 > $O/isref2-60.txt 2>&1
  "$RS" dev/gpdraw-pois2.R base 60 4000 > $O/pois2-base-60.txt 2>&1
  "$RS" dev/gpdraw-pois2.R lane 60 4000 > $O/pois2-lane-60.txt 2>&1
  "$RS" dev/gpdraw-5490.R base > $O/5490-base.txt 2>&1 ) &
( "$RS" dev/gpdraw-isref.R lane 200 2000 20 > $O/isref2-200.txt 2>&1
  "$RS" dev/gpdraw-pois2.R lane 200 4000 > $O/pois2-lane-200.txt 2>&1
  "$RS" dev/gpdraw-pois2.R base 200 4000 > $O/pois2-base-200.txt 2>&1 ) &
wait
grep -h "^ISREF" $O/isref2-60.txt $O/isref2-200.txt
grep -h "^POISP" $O/pois2-*.txt
grep -h "^RE \|^GP \|^POSD" $O/5490-base.txt
echo "DRV4 DONE"
