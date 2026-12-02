#!/bin/bash
# Review of lane ordmix, fix round 1, slot A: w3 (base), defer2 (base),
# then dev/ordmix-r86-defer.R on the lane build for cum_cum (1 + x | g),
# n = 300, seeds 1 to 40 (stops short of the maximum: item 5's path).
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
cd /c/Users/adf44/source/r/frmtmb-wt-ordmix || exit 1
o=dev/reviews/ordmix-rv-out
"$R" dev/reviews/ordmix-rv-w3.R base W "$o/w3-base-W.rds" 0.98,0.999,1,1.001,1.02 > "$o/w3-base-W.log" 2>&1
"$R" dev/reviews/ordmix-rv-defer2.R base > "$o/defer2-base.log" 2>&1
rm -f "$o/r86defer-cum_cum.tsv"
"$R" dev/ordmix-r86-defer.R lane cum_cum slope 300 20 1:40 "$o/r86defer-cum_cum.tsv" > "$o/r86defer-cum_cum.log" 2>&1
echo "ORDMIX-RV done $(date)" >> "$o/drv3A.done"
