#!/bin/bash
# fit-cost runs, base then the lane build, one R process at a time
cd /c/Users/adf44/source/r/frmtmb-wt-parity4 || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
"$R" dev/parity4-fitcost.R base > dev/parity4-out/fitcost-base2.log 2>&1
"$R" dev/parity4-fitcost.R C:/Users/adf44/source/r/wt-parity4-lib > dev/parity4-out/fitcost-new2.log 2>&1
echo "DRIVER DONE"
