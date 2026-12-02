#!/bin/bash
# Lane ordmix fix round 1: the reviewer's battery on the fix build, lane
# arm only (base is the reviewer's): dev/reviews/ordmix-rv-w.R parts U
# and W, one after the other, beside dev/reviews/ordmix-rv-survey.R
# seeds 1 to 10. Two R processes at once. Output dev/ordmix-r86-out/rv/,
# which must hold no survey-lane.tsv before the run (the script appends).
#   bash dev/ordmix-r86-rv.sh [outdir]
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
cd /c/Users/adf44/source/r/frmtmb-wt-ordmix || exit 1
o=${1:-dev/ordmix-r86-out/rv}
( for p in U W; do
    "$R" dev/reviews/ordmix-rv-w.R lane "$p" "$o/w-lane-$p.rds" \
      > "$o/w-lane-$p.log" 2>&1
  done ) &
( "$R" dev/reviews/ordmix-rv-survey.R lane 1:10 "$o/survey-lane.tsv" \
    > "$o/survey-lane.log" 2>&1 ) &
wait
echo "RV DONE" > "$o/rv.done"
