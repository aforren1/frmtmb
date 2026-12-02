#!/bin/bash
# Review of lane ordmix: dev/reviews/ordmix-rv-w.R parts U and W for one
# arm, one R at a time.   bash dev/reviews/ordmix-rv-w.sh <arm>
arm=$1
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
cd /c/Users/adf44/source/r/frmtmb-wt-ordmix || exit 1
o=dev/reviews/ordmix-rv-out
for p in U W; do
  "$R" dev/reviews/ordmix-rv-w.R "$arm" "$p" "$o/w-$arm-$p.rds" \
    > "$o/w-$arm-$p.log" 2>&1
done
echo "ORDMIX-RV done $(date)" >> "$o/w-$arm.done"
