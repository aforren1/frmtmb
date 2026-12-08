#!/bin/bash
# Lane gpjoint: the grid on the lane build (off and lane arms in one
# process), the control classes' base run with reference, and refit on
# the lane, two chains of one R process each.
#   nohup bash dev/gpjoint-final1.sh > dev/gpjoint-out/final1-driver.log 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
O=dev/gpjoint-out
R() { bash dev/gpjoint-run.sh "$@"; }
echo "START $(date +%H:%M:%S)"
(
  R $O/grid-base-ctrl.log dev/gpjoint-grid.R base rv aniso1,hsmix 1:4 "c(40, 80)" 1
  R $O/fgrid-a.log dev/gpjoint-fgrid.R $O/rows-a.txt
  echo "CHAIN A DONE $(date +%H:%M:%S)"
) &
pa=$!
(
  R $O/fgrid-b.log dev/gpjoint-fgrid.R $O/rows-b.txt
  R $O/refit-lane.log dev/gpjoint-refit.R lane 1:10
  R $O/fgrid-ctrl.log dev/gpjoint-fgrid.R $O/rows-ctrl.txt
  echo "CHAIN B DONE $(date +%H:%M:%S)"
) &
pb=$!
wait $pa $pb
echo "FINAL1 DRIVER DONE $(date +%H:%M:%S)"
