#!/bin/bash
# Lane ordmix: one family's 160 default fits of dev/ordstarts-run.R's
# designs through dev/ordmix-r86-defer.R, one design after another.
#   bash dev/ordmix-r86-defer.sh <arm> <family>
arm=$1
fam=$2
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
cd /c/Users/adf44/source/r/frmtmb-wt-ordmix || exit 1
o=dev/ordmix-r86-out
for spec in "int 300 20" "int 1000 50" "slope 300 20" "slope 1000 50"; do
  set -- $spec
  "$R" dev/ordmix-r86-defer.R "$arm" "$fam" "$1" "$2" "$3" "1:40" \
    "$o/defer-$arm-$fam.tsv" >> "$o/defer-$arm-$fam.log" 2>&1
done
echo "DRIVER DONE" >> "$o/defer-$arm-$fam.log"
