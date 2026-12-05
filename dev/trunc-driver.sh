#!/usr/bin/env bash
# Lane trunc: the final pass, one stage after another, at most two R
# processes at a time. Each stage writes its own log under
# dev/trunc-out/; this driver's own log gets one line per stage.
#   nohup bash dev/trunc-driver.sh > dev/trunc-out/driver.log 2>&1 &
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
LANE=C:/Users/adf44/source/r/wt-trunc-lib
O=dev/trunc-out
stage() { echo "$(date '+%F %T') $*"; }
skip_stage() { [[ " ${TRUNC_SKIP:-} " == *" $1 "* ]]; }

# a lane process still reading the lane library: no install under it
for pid in ${WAIT_PIDS:-}; do
  stage "waiting for PID $pid"
  while tasklist //FI "PID eq $pid" | grep -q "$pid"; do sleep 20; done
done

if ! skip_stage install; then
  stage "install core and frmtmb.sample"
  TRUNC_ARM=lane "$RS" dev/trunc-install.R core frmtmb.sample \
    > $O/install-final.txt 2>&1
  # brms 2.24.0 changed the posterior_samples generic, and roxygen then
  # rewrites this file; it is not this lane's
  GIT_OPTIONAL_LOCKS=0 git show HEAD:extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd \
    > extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd
  stage "$(tail -1 $O/install-final.txt)"
fi

if ! skip_stage tails; then
  stage "tails2 lane and base"
  TRUNC_ARM=lane "$RS" dev/trunc-tails2.R > $O/tails2-lane.txt 2>&1 &
  TRUNC_ARM=base "$RS" dev/trunc-tails2.R > $O/tails2-base.txt 2>&1 &
  wait
  stage "$(tail -1 $O/tails2-lane.txt) / $(tail -1 $O/tails2-base.txt)"
fi

if ! skip_stage ungated; then
  stage "ungated tier, every suite"
  : > $O/jobs-all.txt
  for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> $O/jobs-all.txt; done
  for p in coupling eam latent learn ode sample spatial survival; do
    for f in extensions/frmtmb.$p/tests/testthat/test-*.R; do
      echo "frmtmb.$p $f" >> $O/jobs-all.txt
    done
  done
  TRUNC_ARM=lane FRMTMB_BRMS_FIT_TESTS=false bash dev/trunc-par.sh ungated $O/jobs-all.txt 2
  stage "$(tail -1 $O/ungated.log)"
fi

if ! skip_stage gated; then
  stage "gated tier, core files with cens, trunc or a nonlinear body"
  : > $O/jobs-gated.txt
  for f in $(grep -l "skip_unless_brms_fit" tests/testthat/test-*.R); do
    if grep -q "cens(\|trunc(\|nl = TRUE\|nlf(" "$f"; then
      echo "frmtmb $f" >> $O/jobs-gated.txt
    fi
  done
  TRUNC_ARM=lane FRMTMB_BRMS_FIT_TESTS=true bash dev/trunc-par.sh gated $O/jobs-gated.txt 2
  stage "$(tail -1 $O/gated.log)"
fi

if ! skip_stage sessions; then
  stage "sessions, frmtmb and frmtmb.sample"
  FRMTMB_RELLIB=$LANE bash dev/trunc-sessions.sh sessions 2 frmtmb frmtmb.sample
  stage "$(tail -1 $O/sessions.log)"
fi

if ! skip_stage openblas; then
  for v in 0.3.26 0.3.32; do
    stage "OpenBLAS $v lapack build"
    bash dev/ciharden-openblas.sh $v lapack > $O/openblas-$v-build.txt 2>&1
    stage "$(tail -1 $O/openblas-$v-build.txt)"
    : > $O/jobs-ob.txt
    for f in test-trunc-tails test-nl-stan-funs test-cens-windows test-cdfs \
             test-cens-trunc test-cens-lccdf test-families-extreme; do
      echo "frmtmb tests/testthat/$f.R" >> $O/jobs-ob.txt
    done
    echo "frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-loo-newdata-fitted.R" >> $O/jobs-ob.txt
    RS="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe" TRUNC_ARM=lane \
      bash dev/trunc-par.sh ob$v $O/jobs-ob.txt 2
    stage "$(tail -1 $O/ob$v.log)"
  done
  rm -rf dev/ciharden-out
fi

if ! skip_stage check; then
  stage "R CMD check --as-cran, core and frmtmb.sample"
  bash dev/trunc-check.sh > $O/check.txt 2>&1
  stage "$(grep -a 'Status:' $O/check.txt | tr '\n' ' ')"
fi
stage "DRIVER DONE"
