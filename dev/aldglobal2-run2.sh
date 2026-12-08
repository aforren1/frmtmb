#!/usr/bin/env bash
# Lane aldglobal2: the rounding check (lane) beside the profiles of item 3
# (base), then the timing at 1000 and 5000 rows.
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
"$R" dev/aldglobal2-ulps.R lane "c(18, 2, 22)" > dev/aldglobal2-out/ulps-lane.txt 2>&1 &
"$R" dev/aldglobal2-reprofile.R base > dev/aldglobal2-out/reprofile-base.txt 2>&1
wait
"$R" dev/aldglobal2-scaleprof.R lane 1000 E > dev/aldglobal2-out/time-lane-E-1000.txt 2>&1 &
"$R" dev/aldglobal2-scaleprof.R base 5000 D > dev/aldglobal2-out/scaleprof-base-D-5000.txt 2>&1
wait
"$R" dev/aldglobal2-scaleprof.R lane 5000 E > dev/aldglobal2-out/time-lane-E-5000.txt 2>&1
echo "RUN2 DONE"
