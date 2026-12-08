#!/usr/bin/env bash
# Lane slopes2, fix round 1: the final pass, at most two R processes at once: install,
# the ulp draws, OpenBLAS 0.3.26 and 0.3.32 with LAPACK routed (the three
# changed test files and the ulp draws), every suite one file per process
# (2 jobs), the drmTMB-gated file, every suite in one session three ways,
# and R CMD check --as-cran of core. Each step writes a line here.
# Usage: nohup bash dev/slopes2-run3.sh <tag> > dev/slopes2-log/run3-<tag>.log 2>&1 &
tag=$1
WT=/c/Users/adf44/source/r/frmtmb-wt-slopes2
LIB=C:/Users/adf44/source/r/wt-slopes2-lib
cd "$WT" || exit 1
L=dev/slopes2-log
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
echo "START $(date)"
out=$(bash dev/slopes2-install.sh $tag)
echo "$out"
case "$out" in *"exit 0"*) ;; *) echo "RUN FAILED at install"; exit 1;; esac
grep -q "ROX DONE" $L/rox-$tag.log || { echo "RUN FAILED at roxygen"; exit 1; }
NOT_CRAN=true "$RS" dev/slopes2-ulp.R lib ref-$tag > $L/ulp-ref-$tag.log 2>&1
echo "ULP ref:"; grep -E "^(starts|absent|above)" $L/ulp-ref-$tag.log; tail -1 $L/ulp-ref-$tag.log
# OpenBLAS, LAPACK routed, 4 threads as on the runners
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $L/ob$v-build-$tag.log 2>&1
  echo "OB $v build exit $?"
  ROB="$WT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe"
  for f in test-autoscale.R test-slope-center.R test-se-reparam-reml.R test-ranef-centered.R; do
    (
      export NOT_CRAN=true OPENBLAS_NUM_THREADS=4
      export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
      export FRMTMB_STAN_CACHE=$WT/dev/stan-cache
      export FRMTMB_RELLIB="$LIB;C:/Users/adf44/source/r/rellib-r27"
      "$ROB" dev/release/run-tests.R frmtmb tests/testthat/$f > $L/t-$f-ob$v-$tag.log 2>&1
    )
    echo "OB $v $(grep RESULT $L/t-$f-ob$v-$tag.log)"
  done
  NOT_CRAN=true OPENBLAS_NUM_THREADS=4 "$ROB" dev/slopes2-ulp.R lib ob$v-$tag > $L/ulp-ob$v-$tag.log 2>&1
  echo "OB $v ulp:"; grep -E "^(starts|absent|above)" $L/ulp-ob$v-$tag.log
done
rm -rf dev/ciharden-out
echo "OB DONE $(date)"
# every suite, one file per process; the job list is read from the test
# directories now
J=$L/jobs-$tag.txt
: > $J
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> $J; done
for d in extensions/*/; do
  p=$(basename $d)
  for f in $d/tests/testthat/test-*.R; do echo "$p ${f//\/\//\/}" >> $J; done
done
echo "JOBS $(wc -l < $J)"
(
  export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
  export FRMTMB_RELLIB="$LIB;C:/Users/adf44/source/r/rellib-r27"
  bash dev/release/run-par.sh slopes2-suite $J 2 > $L/suite-driver-$tag.log 2>&1
  echo "SUITE $(tail -1 dev/release/slopes2-suite.log)"
  FRMTMB_DRMTMB_FIT_TESTS=true "$RS" dev/release/run-tests.R frmtmb \
    tests/testthat/test-drmtmb-agreement.R > $L/t-drmtmb-$tag.log 2>&1
  echo "DRMTMB $(grep RESULT $L/t-drmtmb-$tag.log)"
  bash dev/release/run-sessions.sh slopes2-sessions 2 > $L/sessions-driver-$tag.log 2>&1
  echo "SESSIONS $(tail -1 dev/release/slopes2-sessions.log)"
)
echo "TESTS DONE $(date)"
bash dev/slopes2-check.sh
cp dev/slopes2-check/check.log $L/check-$tag.log
rm -rf dev/slopes2-check
echo "CHECK $(grep -a '^Status' $L/check-$tag.log)"
echo "RUN DONE $(date)"
