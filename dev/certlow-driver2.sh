#!/usr/bin/env bash
# Lane certlow, second driver (after the item 6 change, "after6"): the
# [JOIN] sample on the item-6 build with the flat-loss tracer, every
# suite one file per process, every suite in one session (forward), and
# R CMD check. Two R processes at a time. Log: dev/certlow-driver2.log.
# Last line: "CERTLOW-DRIVER2 DONE <time>".
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-certlow
: "${TMP:?TMP is unset}"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
MYLIB=C:/Users/adf44/source/r/wt-certlow-lib
BASE=C:/Users/adf44/source/r/rellib-r31
stage() { echo "== $* $(date +%T)"; }

stage "E6: corpus [JOIN] sample on the item-6 build, flat-loss tracer on"
DEF=$(paste -sd, dev/certlow-join-defect.txt)
CON=$(paste -sd, dev/certlow-join-control.txt)
O=dev/certlow-join-after6; rm -rf "$O"
CERTLOW_SE_TRACE=1 FC_MAX_DRAWS=5 bash dev/certlow-corpus/run-all.sh "$MYLIB;$BASE" "$O" "$DEF"
CERTLOW_SE_TRACE=1 FC_MAX_DRAWS=1 bash dev/certlow-corpus/run-all.sh "$MYLIB;$BASE" "$O" "$CON"
bash dev/fitcorpus/rscript.sh dev/certlow-score.R dev/certlow-join-after \
  dev/certlow-join-after6 dev/certlow-sar-before dev/certlow-sar-after \
  > dev/certlow-score6.log 2>&1
grep -a "controls warned\|draws worse\|SCORE DONE\|missing" dev/certlow-score6.log
echo "corpus fits with a flat SE loss (tracer lines per case):"
grep -c "^SELOST_FLAT" "$O"/logs/*.log | grep -v ":0$" || true

stage "C: every suite, one file per process (after6)"
export FRMTMB_RELLIB="$MYLIB"
rm -rf dev/certlow-selost
JL=dev/certlow-suite-jobs.txt; : > "$JL"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$JL"; done
for p in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn frmtmb.ode \
         frmtmb.sample frmtmb.spatial frmtmb.survival; do
  for f in extensions/$p/tests/testthat/test-*.R; do echo "$p $f" >> "$JL"; done
done
bash dev/certlow-run-par.sh certlow-suite "$JL" 2
tail -n 1 dev/certlow-suite.log
grep -a "^RESULT" dev/certlow-suite.log | grep -v "fail=0 err=0" || true
grep -a "^RESULT" dev/certlow-suite.log | grep -v "warn=0" || true
grep -a "NO RESULT" dev/certlow-suite.log || true
echo "test files with a flat SE loss (fits):"
grep -c "^SELOST_FLAT" dev/certlow-selost/*.txt 2>/dev/null || true

stage "D: every suite in one session, forward order (after6)"
bash dev/certlow-run-sessions.sh certlow-sessions 2
grep -a "^SESSION\|^DETAIL\|^LEAK\|NO SESSION\|ran [0-9]* of" dev/certlow-sessions.log | grep -v "extension session state" || true

stage "F: R CMD check --as-cran"
unset FRMTMB_RELLIB
bash dev/certlow-check.sh frmtmb frmtmb.spatial frmtmb.ode

echo "CERTLOW-DRIVER2 DONE $(date +%T)"
