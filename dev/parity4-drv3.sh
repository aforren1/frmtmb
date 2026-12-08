#!/bin/bash
# Lane parity4, fix round of the review of 2026-12-06. Two R processes at
# a time at most. Final line: "DRIVER3 DONE".
#   1. install core and frmtmb.sample
#   2. the records the findings cite: dev/parity4-xbfix.R (the sample
#      fixture over 21 ulp perturbations) and dev/parity4-theta.R
#   3. the changed test files on R's reference BLAS
#   4. the same under OpenBLAS 0.3.26 and 0.3.32 with LAPACK
#   5. every core file, one per process
#   6. core in one session, three orders
#   7. every frmtmb.sample file, and its gated test-pp-output.R
#   8. R CMD check --as-cran of core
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
export R_PARALLEL_PORT=11790
stamp() { echo "[$(date '+%F %T')] $*"; }
CHANGED="test-xbeta-zibb-hurdle-cum.R test-gp-one-position.R test-brms-formula-priors.R test-message-uniqueness.R test-portability.R test-distributional.R"

stamp "1 install"
bash dev/parity4-install.sh frmtmb.sample > dev/parity4-out/drv3-install.log 2>&1
tail -n 1 dev/parity4-out/drv3-install.log

stamp "2 records"
"$RS" dev/parity4-xbfix.R "$LIB" > dev/parity4-out/xbfix-r3.log 2>&1 &
"$RS" dev/parity4-theta.R "$LIB" > dev/parity4-out/theta-r3.log 2>&1
wait
grep "warned:\|^lib:" dev/parity4-out/xbfix-r3.log
grep "theta1\|se\|^lib:" dev/parity4-out/theta-r3.log | head -6

stamp "3 changed files, reference BLAS"
for f in $CHANGED; do
  "$RS" dev/parity4-runtest.R "$LIB" frmtmb tests/testthat/$f \
    > dev/parity4-out/r3-ref-$f.log 2>&1
  grep "RESULT" dev/parity4-out/r3-ref-$f.log || stamp "no RESULT: $f"
done

stamp "4 OpenBLAS"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > dev/parity4-out/ob3-$v-build.log 2>&1 ||
    stamp "OpenBLAS $v build failed"
  OBR="$WT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe"
  if [ -x "$OBR" ]; then
    for f in $CHANGED; do
      "$OBR" dev/parity4-runtest.R "$LIB" frmtmb tests/testthat/$f \
        > dev/parity4-out/r3-ob$v-$f.log 2>&1
      grep "RESULT" dev/parity4-out/r3-ob$v-$f.log || stamp "no RESULT: ob $v $f"
    done
  fi
done
rm -rf "$WT/dev/ciharden-out"

stamp "5 core files"
LIST=dev/parity4-out/jobs-core3.lst
: > "$LIST"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$LIST"; done
bash dev/release/run-par.sh parity4-core3 "$LIST" 2 > dev/parity4-out/drv3-core.log 2>&1
tail -n 1 dev/release/parity4-core3.log
grep "^RESULT" dev/release/parity4-core3.log | grep -v "fail=0 err=0" || true

stamp "6 core sessions"
bash dev/release/run-sessions.sh parity4-sessions3 2 frmtmb > dev/parity4-out/drv3-sessions.log 2>&1
grep "SESSION\|ran" dev/release/parity4-sessions3.log

stamp "7 frmtmb.sample"
LIST=dev/parity4-out/jobs-sample3.lst
: > "$LIST"
for f in extensions/frmtmb.sample/tests/testthat/test-*.R; do
  echo "frmtmb.sample $f" >> "$LIST"
done
bash dev/release/run-par.sh parity4-sample3 "$LIST" 2 > dev/parity4-out/drv3-sample.log 2>&1
tail -n 1 dev/release/parity4-sample3.log
grep "^RESULT" dev/release/parity4-sample3.log | grep -v "fail=0 err=0" || true
echo "frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-pp-output.R" \
  > dev/parity4-out/jobs-gated3.lst
FRMTMB_BRMS_FIT_TESTS=true bash dev/release/run-par.sh parity4-gated3 \
  dev/parity4-out/jobs-gated3.lst 2 > dev/parity4-out/drv3-gated.log 2>&1
grep "RESULT\|ran" dev/release/parity4-gated3.log

stamp "8 R CMD check core"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
export R_LIBS="$LIB;$RELLIB;$UL"
stray=$(find . -path ./dev -prune -o \( -name "testthat-problems.rds" \
  -o -name "_problems" -o -name "Rplots.pdf" -o -name "*.Rcheck" \) -print)
if [ -n "$stray" ]; then stamp "STRAY FILES before the build:"; echo "$stray"; fi
CK="$WT/dev/parity4-check3"
rm -rf "$CK"; mkdir -p "$CK"
cd "$CK" || exit 1
"$RB" CMD build "$WT" > build-core.log 2>&1 || stamp "core build failed"
T=$(ls frmtmb_*.tar.gz 2>/dev/null | head -1)
[ -n "$T" ] && "$RB" CMD check --as-cran "$CK/$T" > check-core.log 2>&1
grep "^Status" check-core.log || tail -n 5 check-core.log
cd "$WT"
stamp "DRIVER3 DONE"
