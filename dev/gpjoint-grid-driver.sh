#!/bin/bash
# Lane gpjoint: the 660-row grid on one arm, one R process at a time.
#   nohup bash dev/gpjoint-grid-driver.sh <arm> <ref 0|1> > dev/gpjoint-out/grid-<arm>-driver.log 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
arm=$1; ref=$2
O=dev/gpjoint-out
R() { bash dev/gpjoint-run.sh "$@"; }
echo "START $(date +%H:%M:%S)"
R $O/grid-$arm-rv.log dev/gpjoint-grid.R $arm rv by3,by3u,byhn,bymix,byiso,zby,pois2,binby,bernby,pby3,gamby 1:4 "c(40, 80)" $ref
R $O/grid-$arm-lane.log dev/gpjoint-grid.R $arm lane byc,by,twoc,two,byp 1:4 "c(40, 80)" $ref
R $O/grid-$arm-n160.log dev/gpjoint-grid.R $arm lane byc,twoc 1:2 160 $ref
echo "GRID DRIVER DONE $arm $(date +%H:%M:%S)"
