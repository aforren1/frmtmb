#!/bin/bash
# Lane parity4's long runs, two R processes at a time at most:
#   1. install core and frmtmb.sample into the lane library
#   2. every test file of core and of the eight extensions, one per
#      process (run-par.sh, N = 2), NOT_CRAN, against the lane build
#   3. the gated files the lane changed, FRMTMB_BRMS_FIT_TESTS
#   4. the lane's numerical test files under OpenBLAS 0.3.26 and 0.3.32
#      with LAPACK
#   5. each package's suite in one session, three orders (run-sessions.sh)
#   6. R CMD check --as-cran of core and of frmtmb.sample
# The final line of the log is "DRIVER DONE".
set -u
WT=/c/Users/adf44/source/r/frmtmb-wt-parity4
LIB=C:/Users/adf44/source/r/wt-parity4-lib
RELLIB=C:/Users/adf44/source/r/rellib-r27
UL=C:/Users/adf44/AppData/Local/R/win-library/4.6
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RB="/c/Program Files/R/R-4.6.1/bin/R.exe"
cd "$WT" || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$WT/dev/stan-cache"
export FRMTMB_RELLIB="$LIB;$RELLIB"
export NOT_CRAN=true
export R_PARALLEL_PORT=11788
stamp() { echo "[$(date '+%F %T')] $*"; }

stamp "1 install"
bash dev/parity4-install.sh frmtmb.sample > dev/parity4-out/drv-install.log 2>&1
tail -n 1 dev/parity4-out/drv-install.log

stamp "2 ungated suites"
LIST=dev/parity4-out/jobs-ungated.lst
: > "$LIST"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$LIST"; done
for e in coupling eam latent learn ode sample spatial survival; do
  for f in extensions/frmtmb.$e/tests/testthat/test-*.R; do
    echo "frmtmb.$e $f" >> "$LIST"
  done
done
stamp "jobs: $(wc -l < "$LIST")"
bash dev/release/run-par.sh parity4-ungated "$LIST" 2 > dev/parity4-out/drv-ungated.log 2>&1
tail -n 2 dev/release/parity4-ungated.log

stamp "3 gated files"
LIST=dev/parity4-out/jobs-gated.lst
cat > "$LIST" <<EOF
frmtmb tests/testthat/test-mo-factor-re.R
frmtmb tests/testthat/test-xbeta-zibb-hurdle-cum.R
frmtmb tests/testthat/test-ordbeta.R
frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-pp-output.R
frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-draws-methods.R
frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-draws-no-stanfit.R
EOF
FRMTMB_BRMS_FIT_TESTS=true bash dev/release/run-par.sh parity4-gated "$LIST" 2 \
  > dev/parity4-out/drv-gated.log 2>&1
tail -n 2 dev/release/parity4-gated.log

stamp "4 OpenBLAS"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > dev/parity4-out/ob-$v-build.log 2>&1 ||
    stamp "OpenBLAS $v build failed"
  OBR="$WT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe"
  if [ -x "$OBR" ]; then
    for f in test-xbeta-zibb-hurdle-cum.R test-hurdle-nb-zoib.R test-ordbeta.R \
             test-mixture-weight-se.R test-gp-one-position.R test-cdfs.R \
             test-ce-default-effects.R test-smooth-population.R; do
      "$OBR" dev/parity4-runtest.R "$LIB" frmtmb tests/testthat/$f \
        > dev/parity4-out/ob-$v-$f.log 2>&1
      grep "RESULT" dev/parity4-out/ob-$v-$f.log || stamp "no RESULT: ob $v $f"
    done
  fi
done

stamp "5 sessions"
bash dev/release/run-sessions.sh parity4-sessions 2 > dev/parity4-out/drv-sessions.log 2>&1
tail -n 2 dev/release/parity4-sessions.log

stamp "6 R CMD check"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
export R_LIBS="$LIB;$RELLIB;$UL"
# a tree with test leftovers is not clean: R CMD build would ship them
stray=$(find . -path ./dev -prune -o \( -name "testthat-problems.rds" \
  -o -name "_problems" -o -name "Rplots.pdf" -o -name "*.Rcheck" \) -print)
if [ -n "$stray" ]; then stamp "STRAY FILES before the build:"; echo "$stray"; fi
CK="$WT/dev/parity4-check"
rm -rf "$CK"; mkdir -p "$CK"
cd "$CK" || exit 1
"$RB" CMD build "$WT" > build-core.log 2>&1 || stamp "core build failed"
T=$(ls frmtmb_*.tar.gz 2>/dev/null | head -1)
[ -n "$T" ] && "$RB" CMD check --as-cran "$T" > check-core.log 2>&1
grep "^Status" check-core.log || tail -n 5 check-core.log
"$RB" CMD build "$WT/extensions/frmtmb.sample" > build-sample.log 2>&1 ||
  stamp "sample build failed"
T=$(ls frmtmb.sample_*.tar.gz 2>/dev/null | head -1)
[ -n "$T" ] && "$RB" CMD check --as-cran "$T" > check-sample.log 2>&1
grep "^Status" check-sample.log || tail -n 5 check-sample.log
cd "$WT"
stamp "DRIVER DONE"
