#!/bin/bash
# Lane gpby, fix round 1, H2: dev/gpby-r87-mgrid.R on the union grid, two
# chains of R processes at once (one process at a time in each chain).
#   nohup bash dev/gpby-r87-mgrid-driver.sh > dev/gpby-r87-out/mg-driver.log 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-gpby || exit 1
O=dev/gpby-r87-out
R() { bash dev/gpby-r87-run.sh "$@"; }
echo "START $(date +%H:%M:%S)"
(
  R $O/mg-rv-a.log dev/gpby-r87-mgrid.R rv by3,by3u,byhn,bymix,byiso,zby 1:4 "c(40, 80)" 1
  echo "CHAIN A DONE $(date +%H:%M:%S)"
) &
pa=$!
(
  R $O/mg-rv-b.log dev/gpby-r87-mgrid.R rv pois2,binby,bernby,pby3,gamby 1:4 "c(40, 80)" 1
  R $O/mg-lane.log dev/gpby-r87-mgrid.R lane byc,by,twoc,two,byp 1:4 "c(40, 80)" 0
  R $O/mg-n160.log dev/gpby-r87-mgrid.R lane byc,twoc 1:2 160 1
  echo "CHAIN B DONE $(date +%H:%M:%S)"
) &
pb=$!
wait $pa $pb
echo "MGRID DRIVER DONE $(date +%H:%M:%S)"
