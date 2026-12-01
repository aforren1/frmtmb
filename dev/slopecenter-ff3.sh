#!/usr/bin/env bash
# Lane slopecenter, fix round 3: the three test files and the fail-first
# arms, two R processes at a time.
cd /c/Users/adf44/source/r/frmtmb-wt-slopecenter || exit 1
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
t=$1
"$R" dev/slopecenter-testfile.R after frmtmb tests/testthat/test-slope-center.R > dev/slopecenter-log/t-center-$t.log 2>&1 &
"$R" dev/slopecenter-testfile.R after frmtmb tests/testthat/test-autoscale.R > dev/slopecenter-log/t-autoscale-$t.log 2>&1
wait
"$R" dev/slopecenter-testfile.R after frmtmb tests/testthat/test-predfix.R > dev/slopecenter-log/t-predfix-$t.log 2>&1 &
"$R" dev/slopecenter-failfirst.R anyfactor > dev/slopecenter-log/failfirst-anyfactor.log 2>&1
wait
"$R" dev/slopecenter-failfirst.R usercoord > dev/slopecenter-log/failfirst-usercoord.log 2>&1 &
"$R" dev/slopecenter-failfirst.R usertape > dev/slopecenter-log/failfirst-usertape.log 2>&1
wait
"$R" dev/slopecenter-failfirst.R noprior > dev/slopecenter-log/failfirst-noprior.log 2>&1
echo FF3 DONE
