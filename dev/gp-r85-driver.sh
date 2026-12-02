#!/usr/bin/env bash
# Lane gp, recheck on frmtmb 0.85.0: install core and the eight extensions,
# the plain suite of every package one file per process, the lane's gated
# files, the three-order sessions, and R CMD check --as-cran of core. At
# most two R processes. Progress and a final line in
# dev/gp-out/r85-driver.txt.
#   nohup bash dev/gp-r85-driver.sh > /dev/null 2>&1 &
WT=C:/Users/adf44/source/r/frmtmb-wt-gp
cd $WT
O=dev/gp-out
L=$O/r85-driver.txt
say() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" >> $L; }
: > $L
say "START pid $$"
bash dev/gp-install-all.sh $O/install13.txt
say "install: $(grep -c 'EXIT 0' $O/install13.txt) of 10 steps exit 0"
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-gp-lib NOT_CRAN=true
libs() { echo "$(grep -h -a -m1 '^lib:' $1/*.txt | grep -c 'wt-gp-lib') of $(ls $1 | wc -l) lib: lines on wt-gp-lib"; }
# the plain suite (no brms gate)
bash dev/release/run-par.sh gp-plain dev/gp-all.jobs 2 >/dev/null 2>&1
cp dev/release/gp-plain.log $O/r85-plain-suite.txt
say "plain suite: $(tail -1 dev/release/gp-plain.log); $(libs dev/release/gp-plain-files)"
# the lane's gated files
FRMTMB_BRMS_FIT_TESTS=true bash dev/release/run-par.sh gp-gated dev/gp-gated.jobs 2 >/dev/null 2>&1
cp dev/release/gp-gated.log $O/r85-gated.txt
say "gated: $(tail -1 dev/release/gp-gated.log); $(libs dev/release/gp-gated-files)"
# three-order sessions
bash dev/release/run-sessions.sh gp-sess 2 >/dev/null 2>&1
cp dev/release/gp-sess.log $O/r85-sessions.txt
say "sessions: $(tail -1 dev/release/gp-sess.log); $(libs dev/release/gp-sess-sessions)"
# R CMD check --as-cran of core
unset NOT_CRAN FRMTMB_RELLIB
bash dev/gp-check.sh > $O/r85-check-driver.txt 2>&1
{ echo "lib: R_LIBS = C:/Users/adf44/source/r/wt-gp-lib;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6 (dev/gp-check.sh)"; cat dev/gp-check/check.txt; } > $O/r85-check-frmtmb.txt
cp dev/gp-check/frmtmb.Rcheck/tests/testthat.Rout* $O/ 2>/dev/null
say "check: $(grep "^Status" dev/gp-check/check.txt)"
rm -rf dev/gp-check
say "GP R85 DRIVER DONE"
