#!/bin/bash
# Reviewer of lane gpjoint: the 660-row grid on the installed lane build
# (install8), one R process at a time, with the lane's own grid script
# (read only), reference off; compared later with grid-base-*.log.
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
O=dev/reviews/gpjoint-rv-out
R() { bash dev/gpjoint-run.sh "$@"; }
echo "START $(date +%H:%M:%S)"
R $O/grid-lane-rv.log dev/gpjoint-grid.R lane rv by3,by3u,byhn,bymix,byiso,zby,pois2,binby,bernby,pby3,gamby 1:4 "c(40, 80)" 0
R $O/grid-lane-lane.log dev/gpjoint-grid.R lane lane byc,by,twoc,two,byp 1:4 "c(40, 80)" 0
R $O/grid-lane-n160.log dev/gpjoint-grid.R lane lane byc,twoc 1:2 160 0
R $O/grid-lane-ctrl.log dev/gpjoint-grid.R lane rv aniso1,hsmix 1:4 "c(40, 80)" 0
echo "RV GRID DRIVER DONE $(date +%H:%M:%S)"
