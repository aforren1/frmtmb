#!/bin/bash
# Review of lane gpby: the grid on both arms, two R processes at once.
#   bash dev/reviews/gpby-rv-grid.sh <tag> <classes> <seeds>
cd /c/Users/adf44/source/r/frmtmb-wt-gpby || exit 1
tag="$1"; classes="$2"; seeds="$3"
out=dev/reviews/gpby-rv-out
mkdir -p $out
bash dev/reviews/gpby-rv-run.sh $out/grid-$tag-before.log dev/reviews/gpby-rv-grid.R before "$classes" "$seeds" &
p1=$!
bash dev/reviews/gpby-rv-run.sh $out/grid-$tag-after.log dev/reviews/gpby-rv-grid.R after "$classes" "$seeds" &
p2=$!
wait $p1 $p2
echo "GRID DRIVER DONE $tag $(date +%H:%M:%S)"
