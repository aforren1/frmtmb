#!/usr/bin/env bash
# Lane smallsilent: the three-order sessions of all nine suites, then
# R CMD check --as-cran of frmtmb, one after the other, so at most two
# R processes run at once. Writes "SMALLSILENT-FINAL done ..." last.
#   nohup bash dev/smallsilent-final-driver.sh > dev/smallsilent-out/final-driver.txt 2>&1 &
WT=C:/Users/adf44/source/r/frmtmb-wt-smallsilent
cd "$WT" || exit 1
LOG="$WT/dev/smallsilent-out/final-driver.txt"
echo "SESSIONS start $(date)"
NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true \
  FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-smallsilent-lib \
  FRMTMB_STAN_CACHE="$WT/dev/stan-cache" \
  bash dev/release/run-sessions.sh smallsilent-sess 2
s=$?
echo "SESSIONS exit $s $(date)"
echo "CHECK start $(date)"
powershell -NoProfile -ExecutionPolicy Bypass -File "$WT/dev/smallsilent-check.ps1"
c=$?
echo "CHECK exit $c $(date)"
echo "SMALLSILENT-FINAL done sessions_exit=$s check_exit=$c $(date)"
