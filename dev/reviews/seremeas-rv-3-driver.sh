#!/usr/bin/env bash
# Runs dev/reviews/seremeas-rv-3.R on both arms, the two arms in parallel
# per design (two R processes at most).
cd /c/Users/adf44/source/r/frmtmb-wt-seremeas
O=dev/reviews/seremeas-rv-out
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
run() {
  tag=$1; shift
  "$R" dev/reviews/seremeas-rv-3.R base "$@" > $O/rv3-$tag-base.log 2>&1 &
  p1=$!
  "$R" dev/reviews/seremeas-rv-3.R lane "$@" > $O/rv3-$tag-lane.log 2>&1 &
  p2=$!
  wait $p1 $p2
}
echo "RV3 start $(date)"
run K4g0d6 4 0 6 1 2 "1:2" "0:4"
run K3g1d6 3 1 6 1 3 "1:2" "0:4"
run K2g1d5 2 1 5 0.5 2.5 "1:2" "0:4"
run K2g0d7s6 2 0 7 1 2 "6:7" "0:4"
echo "RV3 DONE $(date)"
