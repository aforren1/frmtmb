#!/bin/bash
# Lane gpjoint, item 3: dev/gpjoint-cost.R on the lane build, two chains.
#   nohup bash dev/gpjoint-cost1.sh <tag> > dev/gpjoint-out/cost-<tag>-driver.log 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
t=$1
O=dev/gpjoint-out
R() { bash dev/gpjoint-run.sh "$@"; }
echo "START $(date +%H:%M:%S)"
(
  R $O/cost-$t-gamma.log dev/gpjoint-cost.R lane gamma 1:4 "c(40, 80)"
  R $O/cost-$t-sz.log dev/gpjoint-cost.R lane sz 1:4 "c(40, 80)"
  echo "CHAIN A DONE $(date +%H:%M:%S)"
) &
pa=$!
(
  R $O/cost-$t-gsigma.log dev/gpjoint-cost.R lane gsigma 1:10 "c(40, 80, 160)"
  echo "CHAIN B DONE $(date +%H:%M:%S)"
) &
pb=$!
wait $pa $pb
echo "COST DRIVER DONE $t $(date +%H:%M:%S)"
