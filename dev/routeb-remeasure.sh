#!/usr/bin/env bash
# Lane routeb: the lane arm of dev/routeb-measure.sh again after a change
# (the before arms of tag m1 stand), two R processes at a time.
# Usage: nohup bash dev/routeb-remeasure.sh <tag> > dev/routeb-log/remeasure-<tag>.log 2>&1 &
tag=$1
cd /c/Users/adf44/source/r/frmtmb-wt-routeb || exit 1
L=dev/routeb-log
R() { bash dev/routeb-r.sh "$@"; }
echo "START $(date)"
bash dev/routeb-refrun.sh $tag lib > $L/refrun-$tag-lib.log 2>&1 &
for spec in "calib gau" "calib pois" "calib2 gau" "calib2 pois" "sweep gau" "lane gau"; do
  set -- $spec
  rm -f $L/grid-$1-$2-lib-$tag.tsv
  R $L/grid-$1-$2-lib-$tag.log dev/routeb-grid.R lib $L/grid-$1-$2-lib-$tag.tsv $1 $2
done
wait
echo "REF $(tail -n 1 $L/refrun-$tag-lib.log)"
for set in bnd smooth prior oos; do
  R $L/mssum-$set-$tag.txt dev/routeb-mssum.R $set m1:r27 m1:r28 $tag:lib
  echo "MSSUM $set"; sed -n 1,5p $L/mssum-$set-$tag.txt
done
for spec in "calib gau" "calib pois" "calib2 gau" "calib2 pois" "sweep gau" "lane gau"; do
  set -- $spec
  R $L/gridcmp-$1-$2-$tag.txt dev/routeb-gridcmp.R $L/grid-$1-$2-r28-m1.tsv $L/grid-$1-$2-lib-$tag.tsv
  echo "GRIDCMP $1 $2"; head -n 1 $L/gridcmp-$1-$2-$tag.txt
done
echo "REMEASURE DONE $(date)"
