#!/usr/bin/env bash
# Lane certlow: every long run, two R processes at a time, in one
# detached driver. Log: dev/certlow-driver.log. Last line:
# "CERTLOW-DRIVER DONE <time>".
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-certlow
: "${TMP:?TMP is unset}"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
MYLIB=C:/Users/adf44/source/r/wt-certlow-lib
BASE=C:/Users/adf44/source/r/rellib-r31
stage() { echo "== $* $(date +%T)"; }

stage "A: changed test files on rellib-r31 (before)"
mkdir -p dev/certlow-tbefore
A=(frmtmb:tests/testthat/test-se-reparam.R frmtmb:tests/testthat/test-fit-restart.R
   frmtmb:tests/testthat/test-boot.R frmtmb:tests/testthat/test-quad-anchor.R
   frmtmb:tests/testthat/test-conditions.R frmtmb:tests/testthat/test-cert.R
   frmtmb:tests/testthat/test-nl.R
   frmtmb.spatial:extensions/frmtmb.spatial/tests/testthat/test-sar.R
   frmtmb.ode:extensions/frmtmb.ode/tests/testthat/test-ode-nlf.R)
for j in "${A[@]}"; do
  p=${j%%:*}; f=${j#*:}
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
  ( bash dev/certlow-one.sh before "$p" "$f" > "dev/certlow-tbefore/$p--$(basename "$f" .R).txt" 2>&1 ) &
done
wait
grep -a -h "^RESULT" dev/certlow-tbefore/*.txt

stage "B: changed SE and warning test files under OpenBLAS 0.3.26 and 0.3.32"
mkdir -p dev/certlow-tob
B=(frmtmb:tests/testthat/test-cert-flat.R frmtmb:tests/testthat/test-se-reparam.R
   frmtmb:tests/testthat/test-fit-restart.R frmtmb:tests/testthat/test-boot.R
   frmtmb:tests/testthat/test-quad-anchor.R
   frmtmb.spatial:extensions/frmtmb.spatial/tests/testthat/test-sar.R)
for j in "${B[@]}"; do
  p=${j%%:*}; f=${j#*:}
  ( bash dev/certlow-one-ob.sh 0.3.26 "$p" "$f" > "dev/certlow-tob/ob26--$(basename "$f" .R).txt" 2>&1 ) &
  ( bash dev/certlow-one-ob.sh 0.3.32 "$p" "$f" > "dev/certlow-tob/ob32--$(basename "$f" .R).txt" 2>&1 ) &
  wait
done
for t in dev/certlow-tob/*.txt; do echo "$(basename "$t" .txt): $(grep -a "^RESULT" "$t" | tail -1)"; done

stage "E: corpus [JOIN] sample and the sar() control, both arms"
DEF=$(paste -sd, dev/certlow-join-defect.txt)
CON=$(paste -sd, dev/certlow-join-control.txt)
for arm in after before; do
  if [ $arm = after ]; then L="$MYLIB;$BASE"; else L="$BASE"; fi
  O=dev/certlow-join-$arm; rm -rf "$O"
  FC_MAX_DRAWS=5 bash dev/certlow-corpus/run-all.sh "$L" "$O" "$DEF"
  FC_MAX_DRAWS=1 bash dev/certlow-corpus/run-all.sh "$L" "$O" "$CON"
  S=dev/certlow-sar-$arm; rm -rf "$S"
  bash dev/certlow-corpus/run-all.sh "$L" "$S" c-ext-spat-sar-complete
done
bash dev/fitcorpus/rscript.sh dev/certlow-score.R dev/certlow-join-before \
  dev/certlow-join-after dev/certlow-sar-before dev/certlow-sar-after \
  > dev/certlow-score.log 2>&1
grep -a "controls warned\|draws worse\|SCORE DONE\|missing" dev/certlow-score.log

stage "C: every suite, one file per process (after)"
export FRMTMB_RELLIB="$MYLIB"
JL=dev/certlow-suite-jobs.txt; : > "$JL"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$JL"; done
for p in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn frmtmb.ode \
         frmtmb.sample frmtmb.spatial frmtmb.survival; do
  for f in extensions/$p/tests/testthat/test-*.R; do echo "$p $f" >> "$JL"; done
done
bash dev/certlow-run-par.sh certlow-suite "$JL" 2
tail -n 1 dev/certlow-suite.log
grep -a "^RESULT" dev/certlow-suite.log | grep -v "fail=0 err=0" | grep -v "^$" || true
grep -a "^RESULT" dev/certlow-suite.log | grep -v "warn=0" || true
grep -a "NO RESULT" dev/certlow-suite.log || true

stage "D: every suite in one session, forward order (after)"
bash dev/certlow-run-sessions.sh certlow-sessions 2
grep -a "^SESSION\|^DETAIL\|^LEAK\|NO SESSION" dev/certlow-sessions.log | grep -v "extension session state" || true

stage "F: R CMD check --as-cran"
unset FRMTMB_RELLIB
bash dev/certlow-check.sh frmtmb frmtmb.spatial frmtmb.ode

echo "CERTLOW-DRIVER DONE $(date +%T)"
