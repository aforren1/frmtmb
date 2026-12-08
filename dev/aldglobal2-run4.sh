#!/usr/bin/env bash
# Lane aldglobal2: the quantile model's cost on the final build, design E
# at 200 (seeds 1:5), 1000 (1:3) and 5000 (1:2) rows.
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
"$R" dev/aldglobal2-cost.R lane E 5000 1:2 1 > dev/aldglobal2-out/cost2-lane-E5000.txt 2>&1 &
"$R" dev/aldglobal2-cost.R lane E 1000 1:3 1 > dev/aldglobal2-out/cost2-lane-E1000.txt 2>&1
"$R" dev/aldglobal2-cost.R lane E 200 1:5 3 > dev/aldglobal2-out/cost2-lane-E200.txt 2>&1
wait
echo "RUN4 DONE"
