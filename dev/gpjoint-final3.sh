#!/bin/bash
# Lane gpjoint: the profile start's stop at gp_profile_drop = 20 on the
# final build: dev/gpjoint-cost2.R on its three grids and the grid's
# classes that run the profile start (dev/gpjoint-fgrid.R), two chains.
#   nohup bash dev/gpjoint-final3.sh > dev/gpjoint-out/final3-driver.log 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
O=dev/gpjoint-out
R() { bash dev/gpjoint-run.sh "$@"; }
echo "START $(date +%H:%M:%S)"
(
  R $O/fgrid-prof.log dev/gpjoint-fgrid.R $O/rows-prof.txt
  R $O/cost2-gamma.log dev/gpjoint-cost2.R lane gamma 1:4 "c(40, 80)"
  R $O/cost2-sz.log dev/gpjoint-cost2.R lane sz 1:10 "c(40, 80)"
  echo "CHAIN A DONE $(date +%H:%M:%S)"
) &
pa=$!
(
  R $O/cost2-gsigma.log dev/gpjoint-cost2.R lane gsigma 1:10 "c(40, 80, 160)"
  R $O/refit-lane3.log dev/gpjoint-refit.R lane 1:10
  echo "CHAIN B DONE $(date +%H:%M:%S)"
) &
pb=$!
wait $pa $pb
echo "FINAL3 DRIVER DONE $(date +%H:%M:%S)"
