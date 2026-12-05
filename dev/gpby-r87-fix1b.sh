#!/usr/bin/env bash
# Lane gpby, fix round 1: R CMD check of core again, after renaming the
# hazard local `bk` in gp_marginal_joint() (test-bracket-access.R).
#   nohup bash dev/gpby-r87-fix1b.sh > dev/gpby-r87-out/fix1b-driver.log 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-gpby || exit 1
echo "START $(date +%H:%M:%S)"
bash dev/gpby-r87-check.sh
echo "FIX1B DRIVER DONE $(date +%H:%M:%S)"
