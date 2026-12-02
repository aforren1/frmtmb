#!/usr/bin/env bash
# Lane smallsilent, after fix round 1: one detached driver, at most two
# R processes at once, steps one after the other:
#   1. the touched and the families/cdf/cens test files, one per process
#      (run-par.sh, tier smallsilent-touch, 2 at a time);
#   2. OpenBLAS 0.3.26 LAPACK: build the R copy, run test-families-extreme.R;
#   3. the three-order sessions of all nine suites (run-sessions.sh, 2);
#   4. R CMD check --as-cran of frmtmb (dev/smallsilent-check.ps1);
#   5. delete dev/ciharden-out/.
# Last line: "SMALLSILENT-FINAL2 done ...".
#   nohup bash dev/smallsilent-final2-driver.sh > dev/smallsilent-out/final2-driver.txt 2>&1 &
WT=C:/Users/adf44/source/r/frmtmb-wt-smallsilent
LIB=C:/Users/adf44/source/r/wt-smallsilent-lib
cd "$WT" || exit 1
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true FRMTMB_RELLIB="$LIB"
export FRMTMB_STAN_CACHE="$WT/dev/stan-cache"
echo "TOUCH start $(date)"
bash dev/release/run-par.sh smallsilent-touch dev/smallsilent-touch.jobs 2
t=$?
echo "TOUCH exit $t $(date)"
grep -h "^RESULT\|ran " dev/release/smallsilent-touch.log
echo "OPENBLAS start $(date)"
bash dev/ciharden-openblas.sh 0.3.26 lapack > dev/smallsilent-out/ob-build-0326b.txt 2>&1
b=$?
OPENBLAS_NUM_THREADS=4 "$WT/dev/ciharden-out/Rob0.3.26-lapack/bin/Rscript.exe" \
  "$WT/dev/smallsilent-runtest.R" lane frmtmb \
  "$WT/tests/testthat/test-families-extreme.R" \
  > dev/smallsilent-out/ob326b-test-families-extreme.R.txt 2>&1
o=$?
echo "OPENBLAS build_exit $b test_exit $o $(date)"
grep -h "^RESULT\|^FAILED" dev/smallsilent-out/ob326b-test-families-extreme.R.txt
echo "SESSIONS start $(date)"
bash dev/release/run-sessions.sh smallsilent-sess 2
s=$?
echo "SESSIONS exit $s $(date)"
grep -h "SESSION\|ran " dev/release/smallsilent-sess.log
echo "CHECK start $(date)"
powershell -NoProfile -ExecutionPolicy Bypass -File "$WT/dev/smallsilent-check.ps1"
c=$?
echo "CHECK exit $c $(date)"
grep -h "^Status\|CHECK DONE\|NO TARBALL" dev/smallsilent-check/check.log
rm -rf "$WT/dev/ciharden-out"
echo "SMALLSILENT-FINAL2 done touch_exit=$t openblas_test_exit=$o sessions_exit=$s check_exit=$c ciharden_out_deleted=$([ -d "$WT/dev/ciharden-out" ] && echo no || echo yes) $(date)"
