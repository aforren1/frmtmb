#!/usr/bin/env bash
# Lane ordmix fix round 1: the record on the final build, in one
# detached driver, one stage after another, at most 2 R processes:
#   1. the gated core suite, one file per process, 2 at a time
#      (NOT_CRAN=true, FRMTMB_BRMS_FIT_TESTS=true);
#   2. the eight extension suites, the same way (same environment);
#   3. the three-order sessions of all nine packages
#      (dev/release/run-sessions.sh, 2 at a time, same environment);
#   4. R CMD check --as-cran of core (dev/ordmix-r86-check.sh).
# Each stage's last line is copied into the driver log, which ends with
# "ORDMIX-R86 FINAL DONE". The lane library comes first everywhere.
#   nohup bash dev/ordmix-r86-final.sh > dev/ordmix-r86-out/final.log 2>&1 &
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-ordmix
cd "$ROOT" || exit 1
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-ordmix-lib
O=dev/ordmix-r86-out
echo "start $(date)"
bash dev/ordmix-r86-par.sh final-core-gated dev/ordmix-r86-core.jobs 2 lane
echo "stage 1 $(date): $(tail -1 $O/final-core-gated.log)"
bash dev/ordmix-r86-par.sh final-ext-gated dev/ordmix-r86-ext.jobs 2 lane
echo "stage 2 $(date): $(tail -1 $O/final-ext-gated.log)"
bash dev/release/run-sessions.sh ordmix-r86-final-suite 2 \
  > "$O/final-sessions-driver.txt" 2>&1
echo "stage 3 $(date): $(tail -1 dev/release/ordmix-r86-final-suite.log)"
unset FRMTMB_RELLIB FRMTMB_BRMS_FIT_TESTS NOT_CRAN
bash dev/ordmix-r86-check.sh > "$O/final-check.txt" 2>&1
echo "stage 4 $(date): $(grep '^Status' dev/ordmix-r86-check/check.log)"
echo "ORDMIX-R86 FINAL DONE $(date)"
