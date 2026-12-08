#!/usr/bin/env bash
# Lane routeb: the final pass, at most two R processes at once: install,
# the ulp draws, OpenBLAS 0.3.26 and 0.3.32 with LAPACK routed (the test
# files that reach route (b) and the ulp draws), every suite one file per
# process (2 jobs, the brms gate on), the drmTMB-gated file, every suite
# in one session three ways, and R CMD check --as-cran of core. Each
# step writes a line here.
# Usage: nohup bash dev/routeb-final.sh <tag> > dev/routeb-log/final-<tag>.log 2>&1 &
tag=$1
WT=/c/Users/adf44/source/r/frmtmb-wt-routeb
LIB=C:/Users/adf44/source/r/wt-routeb-lib
cd "$WT" || exit 1
L=dev/routeb-log
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
echo "START $(date)"
out=$(bash dev/routeb-install.sh $tag)
echo "$out"
case "$out" in *"exit 0"*) ;; *) echo "RUN FAILED at install"; exit 1;; esac
grep -q "ROX DONE" $L/rox-$tag.log || { echo "RUN FAILED at roxygen"; exit 1; }
bash dev/routeb-ulprun.sh $tag lib > $L/ulprun-$tag.log 2>&1
echo "ULP $(tail -1 $L/ulprun-$tag.log)"
# OpenBLAS, LAPACK routed, 4 threads as on the runners
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $L/ob$v-build-$tag.log 2>&1
  echo "OB $v build exit $?"
  ROB="$WT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe"
  for f in test-slope-center.R test-autoscale.R test-ranef-centered.R test-se-reparam-reml.R; do
    (
      export NOT_CRAN=true OPENBLAS_NUM_THREADS=4
      export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
      export FRMTMB_STAN_CACHE=$WT/dev/stan-cache
      export FRMTMB_RELLIB="$LIB"
      "$ROB" dev/release/run-tests.R frmtmb tests/testthat/$f > $L/t-$f-ob$v-$tag.log 2>&1
    )
    echo "OB $v $(grep RESULT $L/t-$f-ob$v-$tag.log)"
  done
  for spec in "bnd c(1,3,5)" "int 2" "stall 1" "near0 1"; do
    set -- $spec
    OPENBLAS_NUM_THREADS=4 "$ROB" dev/routeb-ulp.R lib $1 "$2" 0:20 > $L/ulp-$1-ob$v-$tag.log 2>&1
    echo "OB $v ulp $1 $(tail -1 $L/ulp-$1-ob$v-$tag.log)"
  done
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
  export FRMTMB_RELLIB="$LIB"
  bash dev/release/run-par.sh routeb-suite $J 2 > $L/suite-driver-$tag.log 2>&1
  echo "SUITE $(tail -1 dev/release/routeb-suite.log)"
  FRMTMB_DRMTMB_FIT_TESTS=true "$RS" dev/release/run-tests.R frmtmb \
    tests/testthat/test-drmtmb-agreement.R > $L/t-drmtmb-$tag.log 2>&1
  echo "DRMTMB $(grep RESULT $L/t-drmtmb-$tag.log)"
  bash dev/release/run-sessions.sh routeb-sessions 2 > $L/sessions-driver-$tag.log 2>&1
  echo "SESSIONS $(tail -1 dev/release/routeb-sessions.log)"
)
echo "TESTS DONE $(date)"
bash dev/routeb-check.sh
cp dev/routeb-check/check.log $L/check-$tag.log
rm -rf dev/routeb-check
echo "CHECK $(grep -a '^Status' $L/check-$tag.log)"
echo "RUN DONE $(date)"
