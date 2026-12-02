#!/usr/bin/env bash
# Lane gp, fix round 1: the whole rerun on the final tree, one step after
# another, at most two R processes at once. Writes its progress and a final
# line to dev/gp-out/fix1-driver.txt.
#   nohup bash dev/gp-fix1-driver.sh > /dev/null 2>&1 &
WT=C:/Users/adf44/source/r/frmtmb-wt-gp
cd $WT
O=dev/gp-out
L=$O/fix1-driver.txt
say() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" >> $L; }
: > $L
say "START pid $$"
bash dev/gp-install.sh $WT $O/install10.txt
say "install: $(tail -1 $O/install10.txt)"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
# the new test files on the lane, then on rellib-r23 alone (seen failing)
FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-gp-lib bash dev/release/run-par.sh gp-new dev/gp-new.jobs 2 >/dev/null 2>&1
cp dev/release/gp-new.log $O/fix1-new-lane.txt
say "new tests lane: $(tail -1 dev/release/gp-new.log)"
( unset FRMTMB_RELLIB; bash dev/release/run-par.sh gp-newbase dev/gp-new.jobs 2 >/dev/null 2>&1 )
{ for f in dev/release/gp-newbase-files/*.txt; do
    grep -a -m1 "^lib:" $f; grep -a "^RESULT\|^DETAIL FAIL" $f; done; } > $O/newbase-r23.txt
say "new tests base: $(grep -c '^lib: .*rellib-r23' $O/newbase-r23.txt) lib lines on rellib-r23"
# OpenBLAS 0.3.26 with LAPACK on the test of the numerical change
bash dev/ciharden-openblas.sh 0.3.26 lapack > $O/fix1-openblas-build.txt 2>&1
rm -rf $O/ob326c
bash dev/gp-openblas-tests.sh 0.3.26 $O/ob326c tests/testthat/test-gp-profile.R
say "openblas: $(head -1 $O/ob326c/summary.txt)"
rm -rf dev/ciharden-out
# every suite, one file per process
FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-gp-lib bash dev/release/run-par.sh gp-all dev/gp-all.jobs 2 >/dev/null 2>&1
cp dev/release/gp-all.log $O/fix1-all-suite.txt
say "suites: $(tail -1 dev/release/gp-all.log)"
# three-order sessions
FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-gp-lib bash dev/release/run-sessions.sh gp-sess 2 >/dev/null 2>&1
cp dev/release/gp-sess.log $O/fix1-sessions.txt
say "sessions: $(tail -1 dev/release/gp-sess.log)"
# R CMD check --as-cran of core
unset NOT_CRAN FRMTMB_BRMS_FIT_TESTS
bash dev/gp-check.sh > $O/fix1-check-driver.txt 2>&1
cp dev/gp-check/check.txt $O/fix1-check-frmtmb.txt
cp dev/gp-check/frmtmb.Rcheck/tests/testthat.Rout* $O/ 2>/dev/null
say "check: $(grep '^Status' dev/gp-check/check.txt)"
rm -rf dev/gp-check
say "GP FIX1 DRIVER DONE"
