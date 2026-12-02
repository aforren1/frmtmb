#!/usr/bin/env bash
# Lane gp, fix round 1 short check: reinstall, test-gp-profile.R on the
# lane and on rellib-r23, OpenBLAS 0.3.26 on it, R CMD check of core. Logs
# to dev/gp-out/fix1b-driver.txt with a final line.
#   nohup bash dev/gp-fix1b-driver.sh > /dev/null 2>&1 &
WT=C:/Users/adf44/source/r/frmtmb-wt-gp
cd $WT
O=dev/gp-out
L=$O/fix1b-driver.txt
say() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" >> $L; }
: > $L
say "START pid $$"
bash dev/gp-install.sh $WT $O/install11.txt
say "install: $(tail -1 $O/install11.txt)"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
echo "frmtmb tests/testthat/test-gp-profile.R" > dev/gp-prof.jobs
FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-gp-lib bash dev/release/run-par.sh gp-prof dev/gp-prof.jobs 1 >/dev/null 2>&1
{ grep -a -m1 "^lib:" dev/release/gp-prof-files/*.txt; grep -a "^RESULT\|^DETAIL" dev/release/gp-prof-files/*.txt; } > $O/fix1b-prof-lane.txt
say "lane: $(grep -a '^RESULT' $O/fix1b-prof-lane.txt)"
( unset FRMTMB_RELLIB; bash dev/release/run-par.sh gp-profbase dev/gp-prof.jobs 1 >/dev/null 2>&1 )
{ grep -a -m1 "^lib:" dev/release/gp-profbase-files/*.txt; grep -a "^RESULT\|^DETAIL" dev/release/gp-profbase-files/*.txt; } > $O/fix1b-prof-base.txt
say "base: $(grep -a '^RESULT' $O/fix1b-prof-base.txt)"
bash dev/ciharden-openblas.sh 0.3.26 lapack > $O/fix1b-openblas-build.txt 2>&1
rm -rf $O/ob326d
bash dev/gp-openblas-tests.sh 0.3.26 $O/ob326d tests/testthat/test-gp-profile.R
say "openblas: $(head -1 $O/ob326d/summary.txt)"
rm -rf dev/ciharden-out
unset NOT_CRAN FRMTMB_BRMS_FIT_TESTS
bash dev/gp-check.sh > $O/fix1b-check-driver.txt 2>&1
cp dev/gp-check/check.txt $O/fix1b-check-frmtmb.txt
cp dev/gp-check/frmtmb.Rcheck/tests/testthat.Rout* $O/ 2>/dev/null
say "check: $(grep '^Status' dev/gp-check/check.txt)"
rm -rf dev/gp-check
say "GP FIX1B DRIVER DONE"
