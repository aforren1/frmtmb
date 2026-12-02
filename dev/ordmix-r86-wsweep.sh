#!/bin/bash
# Lane ordmix: dev/ordmix-r86-wsweep.R on both arms, one R at a time.
#   bash dev/ordmix-r86-wsweep.sh <family> <seeds> [arms]
fam=$1
seeds=$2
arms=${3:-"base lane"}
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
cd /c/Users/adf44/source/r/frmtmb-wt-ordmix || exit 1
o=dev/ordmix-r86-out
for a in $arms; do
  "$R" dev/ordmix-r86-wsweep.R "$a" "$fam" "$seeds" \
    "$o/wsweep-$a-$fam.tsv" > "$o/wsweep-$a-$fam.log" 2>&1
done
echo "DRIVER DONE" >> "$o/wsweep-$fam.done"
