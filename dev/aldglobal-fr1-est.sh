#!/usr/bin/env bash
# Lane aldglobal, fix round 1: the review's estimated-quantile reference
# runs (dev/reviews/aldglobal-review-scale.R) and the multi-start design
# D on the final build, two processes; logs dev/aldglobal-out/fr1-*.txt.
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal
( bash dev/aldglobal-run.sh fr1-scale-est.txt dev/reviews/aldglobal-review-scale.R lane baseE,binE,heavyE,tiesE,mixE,tinyE,wtsE,wtsintE,ytiesE 1:12
  bash dev/aldglobal-run.sh fr1-scale-collE.txt dev/reviews/aldglobal-review-scale.R lane collE 1:3 ) &
( bash dev/aldglobal-run.sh fr1-ms-lane.txt dev/aldglobal-multistart.R lane D,F2,H2 1:40
  bash dev/aldglobal-run.sh fr1-cost-lane.txt dev/aldglobal-cost.R lane "c(200,1000,5000)" 1:3 ) &
wait
