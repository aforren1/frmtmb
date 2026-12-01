#!/usr/bin/env bash
# Lane aldglobal, fix round 2: the 5381 counts on both seed sets, then
# the scan's cost (the review's F3 rows and the in-process timing), two
# R processes at a time; logs dev/aldglobal-out/fr2-*.txt.
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal
( bash dev/aldglobal-run.sh fr2-elfcount2-lane.txt dev/aldglobal-elfcount2.R lane "c(0.1, 0.25, 0.5, 1)" ) &
( bash dev/aldglobal-run.sh fr2-short-elfcount.txt dev/reviews/aldglobal-short-elfcount.R "c(0.1, 0.25, 0.5, 1)" ) &
wait
( bash dev/aldglobal-run.sh fr2-elf23-lane.txt dev/reviews/aldglobal-review-elf.R lane 2,3 ) &
( bash dev/aldglobal-run.sh fr2-scancost.txt dev/aldglobal-scancost.R ) &
wait
