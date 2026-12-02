#!/bin/bash
# Review of lane ordmix: the survey, defer and floor probes, both arms, one
# R at a time.   bash dev/reviews/ordmix-rv-drv2.sh
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
cd /c/Users/adf44/source/r/frmtmb-wt-ordmix || exit 1
o=dev/reviews/ordmix-rv-out
for a in base lane; do
  rm -f "$o/survey-$a.tsv"
  "$R" dev/reviews/ordmix-rv-survey.R "$a" 1:10 "$o/survey-$a.tsv" \
    > "$o/survey-$a.log" 2>&1
done
for a in base lane; do
  "$R" dev/reviews/ordmix-rv-defer.R "$a" > "$o/defer-$a.log" 2>&1
done
for a in base lane; do
  "$R" dev/reviews/ordmix-rv-floor.R "$a" "$o/floor-$a.rds" \
    > "$o/floor-$a.log" 2>&1
done
echo "ORDMIX-RV done $(date)" >> "$o/drv2.done"
