#!/bin/sh
# Lane nestq: the long runs, one stage after another, at most two R
# processes at a time. Log: dev/nestq-driver.log (its last line is
# "DRIVER DONE").
#   S1  two chains in parallel:
#       a) dev/nestq-ref.R (reference maxima, base build)
#       b) dev/nestq-dstarts-nest.R on the base build, then on the lane
#          build; then test-quadrature-nested.R timed on both builds
#   S2  the core suite, one file per process, two at a time
#       (dev/release/run-par.sh, tier nestq-core)
#   S3  the core suite in one session (dev/release/run-session.R),
#       beside S4
#   S4  the new test under OpenBLAS 0.3.26 and 0.3.32 with LAPACK
#       (dev/ciharden-openblas.sh), then dev/ciharden-out/ removed
#   S5  R CMD check --as-cran of core in dev/nestq-check/
ROOT=/c/Users/adf44/source/r/frmtmb-wt-nestq
cd "$ROOT" || exit 1
LOG="$ROOT/dev/nestq-driver.log"
LANE=C:/Users/adf44/source/r/wt-nestq-lib
BASE=C:/Users/adf44/source/r/rellib-r29
USERLIB=C:/Users/adf44/AppData/Local/R/win-library/4.6
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export TMP="${TMP:-C:/Users/adf44/AppData/Local/Temp/2}"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
NEWT="a restart off alpha = 0 reports the nested rule anchored there"
say() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" >> "$LOG"; }
: > "$LOG"
say "DRIVER START pid $$"

say "S1 start"
( sh dev/nestq-run.sh dev/nestq-ref.R dev/nestq-ref.log; say "S1a ref done" ) &
(
  NESTQ_LIB= sh dev/nestq-run.sh dev/nestq-dstarts-nest.R dev/nestq-dstarts-r29.log
  say "S1b dstarts base done"
  NESTQ_LIB=$LANE sh dev/nestq-run.sh dev/nestq-dstarts-nest.R dev/nestq-dstarts-lane.log
  say "S1b dstarts lane done"
  NESTQ_LIB= sh dev/nestq-run.sh dev/nestq-testfile.R dev/nestq-cost-nested-r29.log frmtmb tests/testthat/test-quadrature-nested.R
  NESTQ_LIB=$LANE sh dev/nestq-run.sh dev/nestq-testfile.R dev/nestq-cost-nested-lane.log frmtmb tests/testthat/test-quadrature-nested.R
  say "S1b cost runs done"
) &
wait
say "S1 done"

say "S2 start"
ls tests/testthat/test-*.R | sed 's/^/frmtmb /' > dev/nestq-core-jobs.txt
say "S2 jobs $(wc -l < dev/nestq-core-jobs.txt)"
FRMTMB_RELLIB="$LANE;$BASE" bash dev/release/run-par.sh nestq-core dev/nestq-core-jobs.txt 2 >> "$LOG" 2>&1
say "S2 done: $(tail -1 dev/release/nestq-core.log)"

say "S3+S4 start"
( FRMTMB_RELLIB="$LANE;$BASE" "$RS" dev/release/run-session.R frmtmb forward > dev/nestq-session.log 2>&1
  say "S3 session done: $(grep -a '^SESSION' dev/nestq-session.log | tail -1)" ) &
(
  for v in 0.3.26 0.3.32; do
    bash dev/ciharden-openblas.sh $v lapack > dev/nestq-openblas-$v-build.log 2>&1
    say "S4 build $v exit $?"
    OB="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
    OPENBLAS_NUM_THREADS=4 NESTQ_LIB=$LANE "$OB" dev/nestq-testfile.R frmtmb tests/testthat/test-quadrature-nested.R "$NEWT" > dev/nestq-openblas-$v-test.log 2>&1
    say "S4 test $v: $(grep -a '^RESULT' dev/nestq-openblas-$v-test.log | tail -1)"
  done
  rm -rf dev/ciharden-out
  say "S4 ciharden-out removed"
) &
wait
say "S3+S4 done"

say "S5 start"
rm -rf dev/nestq-check; mkdir -p dev/nestq-check
(
  cd dev/nestq-check || exit 1
  export PATH="$PATH:/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows"
  export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
  export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
  export R_LIBS="$LANE;$BASE;$USERLIB"
  unset NOT_CRAN FRMTMB_BRMS_FIT_TESTS
  "/c/Program Files/R/R-4.6.1/bin/R.exe" CMD build --no-manual "$ROOT" > build.log 2>&1
  tb=$(ls frmtmb_*.tar.gz | head -1)
  "/c/Program Files/R/R-4.6.1/bin/R.exe" CMD check --as-cran "$tb" > check.log 2>&1
)
say "S5 done: $(grep -a '^Status' dev/nestq-check/check.log | tail -1)"
say "DRIVER DONE"
