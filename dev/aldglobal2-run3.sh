#!/usr/bin/env bash
# Lane aldglobal2: the scale search's cost base and lane, bit for bit;
# the quantile model's cost at 1000 and 5000 rows; item 3's profiles.
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
"$R" dev/aldglobal2-cost.R base D 5000 1:3 > dev/aldglobal2-out/cost-base-D5000.txt 2>&1 &
"$R" dev/aldglobal2-cost.R lane D 5000 1:3 > dev/aldglobal2-out/cost-lane-D5000.txt 2>&1
wait
"$R" dev/aldglobal2-cost.R base D 1000 1:3 > dev/aldglobal2-out/cost-base-D1000.txt 2>&1 &
"$R" dev/aldglobal2-cost.R lane D 1000 1:3 > dev/aldglobal2-out/cost-lane-D1000.txt 2>&1
wait
"$R" dev/aldglobal2-cost.R lane E 1000 1:3 1 > dev/aldglobal2-out/cost-lane-E1000.txt 2>&1 &
"$R" dev/aldglobal2-reprofile.R base > dev/aldglobal2-out/reprofile2-base.txt 2>&1
wait
"$R" dev/aldglobal2-cost.R lane E 5000 1:2 1 > dev/aldglobal2-out/cost-lane-E5000.txt 2>&1
echo "RUN3 DONE"
