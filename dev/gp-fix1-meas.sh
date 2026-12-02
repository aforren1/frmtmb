#!/usr/bin/env bash
# Lane gp, fix round 1: measurements of the profile change, two R processes.
cd C:/Users/adf44/source/r/frmtmb-wt-gp
O=dev/gp-out
( R_PARALLEL_PORT=11971 bash dev/gp-r.sh dev/gp-gscost.R $O/gscost4-1to5.txt 1:5
  R_PARALLEL_PORT=11971 bash dev/gp-r.sh dev/reviews/gp-rv-scope.R $O/fix1-scope-sz.txt sz 1:4 ) &
( R_PARALLEL_PORT=11972 bash dev/gp-r.sh dev/gp-gscost.R $O/gscost4-6to10.txt 6:10
  R_PARALLEL_PORT=11972 bash dev/gp-r.sh dev/reviews/gp-rv-scope.R $O/fix1-scope-gamma.txt gamma 1:4 ) &
wait
echo FIX1 MEAS DONE > $O/fix1-meas.done
