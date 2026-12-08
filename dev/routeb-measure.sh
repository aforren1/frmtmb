#!/usr/bin/env bash
# Lane routeb: the measurements on the final build, two R processes at a
# time: the multi-start reference on every case set for 0.88.0 (r28),
# 0.87.1 (r27) and the lane (lib); the default alone on the slopecenter
# and slopes2 grids, before (r28) and after (lib); the cost of the
# default's starts, both at once; then the summaries.
# Usage: nohup bash dev/routeb-measure.sh <tag> > dev/routeb-log/measure-<tag>.log 2>&1 &
tag=$1
cd /c/Users/adf44/source/r/frmtmb-wt-routeb || exit 1
L=dev/routeb-log
R() { bash dev/routeb-r.sh "$@"; }
echo "START $(date)"
bash dev/routeb-refrun.sh $tag r28 > $L/refrun-$tag-r28.log 2>&1 &
bash dev/routeb-refrun.sh $tag lib > $L/refrun-$tag-lib.log 2>&1 &
wait
bash dev/routeb-refrun.sh $tag r27 > $L/refrun-$tag-r27.log 2>&1
echo "REF $(tail -1 $L/refrun-$tag-r28.log) | $(tail -1 $L/refrun-$tag-lib.log) | $(tail -1 $L/refrun-$tag-r27.log)"
for spec in "calib gau" "calib pois" "calib2 gau" "calib2 pois" "sweep gau" "lane gau"; do
  set -- $spec
  for arm in r28 lib; do
    rm -f $L/grid-$1-$2-$arm-$tag.tsv
    R $L/grid-$1-$2-$arm-$tag.log dev/routeb-grid.R $arm $L/grid-$1-$2-$arm-$tag.tsv $1 $2 &
  done
  wait
  echo "GRID $1 $2 $(tail -2 $L/grid-$1-$2-r28-$tag.log | tr '\n' ' ') | $(tail -2 $L/grid-$1-$2-lib-$tag.log | tr '\n' ' ') $(date)"
done
rm -f $L/mscost-base-$tag.tsv $L/mscost-lib-$tag.tsv
R $L/mscost-base-$tag.log dev/routeb-mscost.R base $L/mscost-base-$tag.tsv &
R $L/mscost-lib-$tag.log dev/routeb-mscost.R lib $L/mscost-lib-$tag.tsv &
wait
echo "COST $(tail -1 $L/mscost-base-$tag.log) | $(tail -1 $L/mscost-lib-$tag.log) $(date)"
for set in bnd smooth prior oos; do
  R $L/mssum-$set-$tag.txt dev/routeb-mssum.R $set $tag:r27 $tag:r28 $tag:lib
  echo "MSSUM $set"
  sed -n 1,5p $L/mssum-$set-$tag.txt
done
for spec in "calib gau" "calib pois" "calib2 gau" "calib2 pois" "sweep gau" "lane gau"; do
  set -- $spec
  R $L/gridcmp-$1-$2-$tag.txt dev/routeb-gridcmp.R $L/grid-$1-$2-r28-$tag.tsv $L/grid-$1-$2-lib-$tag.tsv
  echo "GRIDCMP $1 $2"
  head -1 $L/gridcmp-$1-$2-$tag.txt
done
R $L/mscostsum-$tag.txt dev/routeb-mscostsum.R $L/mscost-base-$tag.tsv $L/mscost-lib-$tag.tsv
echo "COSTSUM"
tail -4 $L/mscostsum-$tag.txt
echo "MEASURE DONE $(date)"
