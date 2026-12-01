#!/usr/bin/env bash
# Lane aldglobal, fix round 1: the review's reference runs of the scale
# search (dev/reviews/aldglobal-review-scale.R) on the fixed build, two
# processes; logs dev/aldglobal-out/fr1-scale-*.txt.
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal
( bash dev/aldglobal-run.sh fr1-scale-fixed.txt dev/reviews/aldglobal-review-scale.R lane base,bin,coll,heavy,mix,offmu,p02,p98,scaled,ties,tiny,tiny5,wts,wtsint,yties 1:20 ) &
( bash dev/aldglobal-run.sh fr1-scale-est.txt dev/reviews/aldglobal-review-scale.R lane baseE,binE,heavyE,tiesE,mixE,tinyE,wtsE,wtsintE,ytiesE 1:12
  bash dev/aldglobal-run.sh fr1-scale-collE.txt dev/reviews/aldglobal-review-scale.R lane collE 1:3 ) &
wait
