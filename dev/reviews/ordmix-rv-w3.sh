#!/bin/bash
# Review of lane ordmix, fix round 1: dev/reviews/ordmix-rv-w3.R part W at
# scales below and around 1, one arm.   bash dev/reviews/ordmix-rv-w3.sh <arm>
arm=$1
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
cd /c/Users/adf44/source/r/frmtmb-wt-ordmix || exit 1
o=dev/reviews/ordmix-rv-out
"$R" dev/reviews/ordmix-rv-w3.R "$arm" W "$o/w3-$arm-W.rds" 0.98,0.999,1,1.001,1.02 \
  > "$o/w3-$arm-W.log" 2>&1
echo "ORDMIX-RV done $(date)" >> "$o/w3-$arm.done"
