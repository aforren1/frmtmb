#!/usr/bin/env bash
# Runs dev/reviews/seremeas-rv-5.R on both arms, two R processes at most.
cd /c/Users/adf44/source/r/frmtmb-wt-seremeas
O=dev/reviews/seremeas-rv-out
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
run() {
  tag=$1; shift
  "$R" dev/reviews/seremeas-rv-5.R base "$@" > $O/rv5-$tag-base.log 2>&1 &
  p1=$!
  "$R" dev/reviews/seremeas-rv-5.R lane "$@" > $O/rv5-$tag-lane.log 2>&1 &
  p2=$!
  wait $p1 $p2
}
echo "RV5 start $(date)"
run K2g0d7s7 2 0 7 1 2 "7" "0:4"
run K4g0d6s1 4 0 6 1 2 "1" "0:4"
run K3g1d6s1 3 1 6 1 3 "1" "0:4"
echo "RV5 DONE $(date)"
