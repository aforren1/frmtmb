#!/usr/bin/env bash
# Lane aldglobal2, item 4: the 150 stops and smoothing 1, base (Laplace and
# the scan) against the lane's route (quadrature), two processes.
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
"$R" dev/aldglobal2-elfcount3.R base "c(0.1, 0.25, 0.5, 1)" auto > dev/aldglobal2-out/elfcount3-base.txt 2>&1 &
"$R" dev/aldglobal2-elfcount3.R lane "c(0.1, 0.25, 0.5, 1)" auto > dev/aldglobal2-out/elfcount3-lane.txt 2>&1
wait
echo "ELFRUN DONE"
