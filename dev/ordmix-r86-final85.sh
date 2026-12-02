#!/usr/bin/env bash
# Lane ordmix, after the move onto 0.85.0: the record on the moved build,
# in one detached driver, one stage after another, at most 2 R processes:
#   1. the plain core suite, one file per process, 2 at a time
#      (NOT_CRAN=true, gates off);
#   2. the eight extension suites, the same way;
#   3. the lane's gated files (dev/ordmix-r86-gated85.jobs: the ordinal
#      mixture's brms file and the gated files that fit weighted models),
#      with FRMTMB_BRMS_FIT_TESTS=true;
#   4. the three-order sessions of all nine packages (plain);
#   5. R CMD check --as-cran of core (no NOT_CRAN), with a lib: line.
# Each stage's last line is copied into the driver log, which ends with
# "ORDMIX-R86 FINAL85 DONE". The lane library comes first everywhere.
#   nohup bash dev/ordmix-r86-final85.sh > dev/ordmix-r86-out/final85.log 2>&1 &
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-ordmix
cd "$ROOT" || exit 1
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export NOT_CRAN=true
unset FRMTMB_BRMS_FIT_TESTS
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-ordmix-lib
O=dev/ordmix-r86-out
echo "start $(date)"
bash dev/ordmix-r86-par.sh f85-core dev/ordmix-r86-core.jobs 2 lane
echo "stage 1 $(date): $(tail -1 $O/f85-core.log)"
bash dev/ordmix-r86-par.sh f85-ext dev/ordmix-r86-ext.jobs 2 lane
echo "stage 2 $(date): $(tail -1 $O/f85-ext.log)"
FRMTMB_BRMS_FIT_TESTS=true \
  bash dev/ordmix-r86-par.sh f85-gated dev/ordmix-r86-gated85.jobs 2 lane
echo "stage 3 $(date): $(tail -1 $O/f85-gated.log)"
bash dev/release/run-sessions.sh ordmix-r86-f85-suite 2 \
  > "$O/f85-sessions-driver.txt" 2>&1
echo "stage 4 $(date): $(tail -1 dev/release/ordmix-r86-f85-suite.log)"
unset FRMTMB_RELLIB NOT_CRAN
"$RS" dev/ordmix-r86-libline.R
bash dev/ordmix-r86-check.sh > "$O/f85-check.txt" 2>&1
echo "stage 5 $(date): $(grep '^Status' dev/ordmix-r86-check/check.log)"
echo "ORDMIX-R86 FINAL85 DONE $(date)"
