#!/usr/bin/env bash
# Lane smallsilent, on frmtmb 0.85.0 (cdef52b7) with the lane's edits,
# core and all 8 extensions installed from this tree into the lane
# library. One detached driver, at most two R processes at once, steps
# one after the other:
#   1. the full plain suite (NOT_CRAN=true), core and extensions, one
#      file per process, 2 at a time (run-par.sh, tier smallsilent-all85);
#   2. the lane's files with the brms gate on (FRMTMB_BRMS_FIT_TESTS=true;
#      tier smallsilent-touch85);
#   3. the three-order sessions of all nine suites, plain (run-sessions.sh,
#      tier smallsilent-sess85, 2 at a time);
#   4. R CMD check --as-cran of frmtmb (dev/smallsilent-check.ps1).
# Every per-file and per-session log has a lib: line; the check log
# starts with one. Last line: "SMALLSILENT-FINAL3 done ...".
#   nohup bash dev/smallsilent-final3-driver.sh > dev/smallsilent-out/final3-driver.txt 2>&1 &
WT=C:/Users/adf44/source/r/frmtmb-wt-smallsilent
LIB=C:/Users/adf44/source/r/wt-smallsilent-lib
cd "$WT" || exit 1
export NOT_CRAN=true FRMTMB_RELLIB="$LIB"
export FRMTMB_STAN_CACHE="$WT/dev/stan-cache"
unset FRMTMB_BRMS_FIT_TESTS
echo "lib: driver FRMTMB_RELLIB=$LIB, frmtmb $(grep '^Version' $LIB/frmtmb/DESCRIPTION)"
echo "SUITE start $(date)"
bash dev/release/run-par.sh smallsilent-all85 dev/smallsilent-all85.jobs 2
a=$?
echo "SUITE exit $a $(date)"
tail -1 dev/release/smallsilent-all85.log
grep -h "^RESULT" dev/release/smallsilent-all85.log | awk '$4 != "fail=0" || $5 != "err=0"'
echo "GATED start $(date)"
FRMTMB_BRMS_FIT_TESTS=true bash dev/release/run-par.sh smallsilent-touch85 dev/smallsilent-touch.jobs 2
g=$?
echo "GATED exit $g $(date)"
grep -h "^RESULT\| ran " dev/release/smallsilent-touch85.log
echo "SESSIONS start $(date)"
bash dev/release/run-sessions.sh smallsilent-sess85 2
s=$?
echo "SESSIONS exit $s $(date)"
grep -h "SESSION\| ran " dev/release/smallsilent-sess85.log
echo "untagged LEAK lines: $(grep -h 'LEAK' dev/release/smallsilent-sess85.log | grep -v -c 'with load of\|extension session state')"
echo "CHECK start $(date)"
powershell -NoProfile -ExecutionPolicy Bypass -File "$WT/dev/smallsilent-check.ps1"
c=$?
echo "CHECK exit $c $(date)"
grep -h "^lib:\|^Status\|CHECK DONE\|NO TARBALL" dev/smallsilent-check/check.log
echo "SMALLSILENT-FINAL3 done suite_exit=$a gated_exit=$g sessions_exit=$s check_exit=$c $(date)"
