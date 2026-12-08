#!/bin/bash
# Lane gpjoint: the measurements on the final build, two chains of one R
# process each: the grid (off and lane arms in one process), refit, the
# profile start's cost (dev/gpjoint-cost2.R) and the new tests' assertions
# on 21 roundings of the data.
#   nohup bash dev/gpjoint-final2.sh > dev/gpjoint-out/final2-driver.log 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
O=dev/gpjoint-out
R() { bash dev/gpjoint-run.sh "$@"; }
echo "START $(date +%H:%M:%S)"
(
  R $O/fgrid-a.log dev/gpjoint-fgrid.R $O/rows-a.txt
  R $O/fgrid-ctrl.log dev/gpjoint-fgrid.R $O/rows-ctrl.txt
  R $O/cost2-gamma.log dev/gpjoint-cost2.R lane gamma 1:4 "c(40, 80)"
  R $O/cost2-sz.log dev/gpjoint-cost2.R lane sz 1:10 "c(40, 80)"
  echo "CHAIN A DONE $(date +%H:%M:%S)"
) &
pa=$!
(
  R $O/fgrid-b.log dev/gpjoint-fgrid.R $O/rows-b.txt
  R $O/refit-lane.log dev/gpjoint-refit.R lane 1:10
  R $O/ulp-lane.log dev/gpjoint-ulp.R lane
  R $O/cost2-gsigma.log dev/gpjoint-cost2.R lane gsigma 1:10 "c(40, 80, 160)"
  echo "CHAIN B DONE $(date +%H:%M:%S)"
) &
pb=$!
wait $pa $pb
echo "FINAL2 DRIVER DONE $(date +%H:%M:%S)"
