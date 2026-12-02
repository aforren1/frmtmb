#!/usr/bin/env bash
# Lane drawlaw, fix round 1, final pass on the lane library: install,
# the touched test files, every suite one file per process, the gated
# tier, one session per suite three ways, and R CMD check --as-cran of
# core, in that order, at most two R processes at a time. Progress lines
# go to dev/drawlaw-out/final-driver.txt.
#   bash dev/drawlaw-final.sh
set -u
# started detached (Start-Process), the shell has no Git Bash PATH
export PATH="/usr/bin:/bin:$PATH"
: "${TMP:=C:/Users/adf44/AppData/Local/Temp/2}"; export TMP TEMP="$TMP"
ROOT=C:/Users/adf44/source/r/frmtmb-wt-drawlaw
cd "$ROOT" || exit 1
L=C:/Users/adf44/source/r/wt-drawlaw-lib
LOG=dev/drawlaw-out/final-driver.txt
say() { echo "$(date '+%H:%M:%S') $*" >> "$LOG"; }
: > "$LOG"
say "start pid $$"
DRAWLAW_LIB=$L bash dev/drawlaw-install.sh > dev/drawlaw-out/install-final.txt 2>&1
tail -1 dev/drawlaw-out/install-final.txt | grep -q INSTALLED || {
  say "INSTALL FAILED"; exit 1; }
say "installed"
for f in test-predict-draw-check test-predict-draw-edge test-gr-by \
         test-conditions-census; do
  bash dev/drawlaw-run.sh dev/drawlaw-out/final-t-$f.txt \
    dev/drawlaw-run-tests.R frmtmb tests/testthat/$f.R
done
say "touched: $(grep -h '^RESULT' dev/drawlaw-out/final-t-*.txt | tr '\n' ' ')"
( export NOT_CRAN=true
  bash dev/drawlaw-run-par.sh all dev/drawlaw-jobs-all.lst 2 \
    > dev/drawlaw-out/final-suite.txt 2>&1 )
say "suite: $(tail -1 dev/drawlaw-all.log)"
( export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true FRMTMB_DRMTMB_FIT_TESTS=true
  bash dev/drawlaw-run-par.sh gated dev/drawlaw-jobs-gated.lst 2 \
    > dev/drawlaw-out/final-gated.txt 2>&1 )
say "gated: $(tail -1 dev/drawlaw-gated.log)"
( export NOT_CRAN=true FRMTMB_RELLIB=$L
  bash dev/release/run-sessions.sh drawlaw 2 \
    > dev/drawlaw-out/final-sessions.txt 2>&1 )
say "sessions: $(tail -1 dev/release/drawlaw.log)"
bash dev/drawlaw-check.sh > dev/drawlaw-out/final-check.txt 2>&1
say "check: $(grep '^Status' dev/drawlaw-out/final-check.txt)"
if [ -f dev/drawlaw-check/check.txt ]; then
  grep -E "^Status|NOTE|WARNING|ERROR|Running|OK$" dev/drawlaw-check/check.txt \
    > dev/drawlaw-out/check-status-final.txt
  rm -rf dev/drawlaw-check
fi
say "FINAL DONE"
