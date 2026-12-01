#!/bin/sh
# Lane slopecenter: the four calibration grid runs of one arm, in turn.
# Usage: sh dev/slopecenter-grids.sh <before|after> <tag>
arm=$1
tag=$2
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
for g in calib calib2; do
  for fam in gau pois; do
    "$R" dev/slopecenter-$g.R $fam $arm dev/slopecenter-log/$g-$fam-$tag.tsv \
      > dev/slopecenter-log/$g-$fam-$tag.log 2>&1
  done
done
echo GRIDS DONE
