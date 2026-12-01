#!/usr/bin/env bash
# Lane aldglobal, fix round 1: the review's cost runs on the final build
# (the work cap at 20000 rows; the sawtooth scan at 1000 and 5000 rows
# and the bootstraps), then the 5381 counts; two processes at a time.
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal
( bash dev/aldglobal-run.sh fr1-cap.txt dev/reviews/aldglobal-review-cap.R lane ) &
( bash dev/aldglobal-run.sh fr1-elf23-lane.txt dev/reviews/aldglobal-review-elf.R lane 2,3 ) &
wait
bash dev/aldglobal-run.sh fr1-elfcount2-lane.txt dev/aldglobal-elfcount2.R lane "c(0.1, 0.25, 0.5, 1)"
