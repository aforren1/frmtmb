#!/bin/bash
# Lane parity4, second driver: verify the bf() fix (one message site, a
# repeated left-side name read once) and the OpenBLAS warning's origin.
#   1. install core
#   2. brms 2.24.0 on bf(y ~ x, sigma + sigma ~ x)
#   3. the bf() test files on the lane build
#   4. test-xbeta-zibb-hurdle-cum.R under OpenBLAS 0.3.26 LAPACK on
#      rellib-r27 (does its warning come with the base?)
#   5. every core test file, one per process, two at a time
#   6. R CMD check --as-cran of core
# Final line: "DRIVER2 DONE".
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
export R_PARALLEL_PORT=11789
stamp() { echo "[$(date '+%F %T')] $*"; }
stamp "1 install"
bash dev/parity4-install.sh > dev/parity4-out/drv2-install.log 2>&1
tail -n 1 dev/parity4-out/drv2-install.log
stamp "2 brms"
"$RS" dev/parity4-brmsbf2.R > dev/parity4-out/brmsbf2.log 2>&1
grep "brms\|messages\|pforms" dev/parity4-out/brmsbf2.log
stamp "3 bf() files"
for f in test-portability.R test-message-uniqueness.R test-brms-formula-priors.R \
         test-distributional.R test-nlf.R test-update-pool.R \
         test-brms-surface-mixed.R; do
  "$RS" dev/parity4-runtest.R "$LIB" frmtmb tests/testthat/$f \
    > dev/parity4-out/v2-$f.log 2>&1
  grep "RESULT" dev/parity4-out/v2-$f.log || stamp "no RESULT: $f"
done
stamp "4 OpenBLAS 0.3.26 base arm"
OBR="$WT/dev/ciharden-out/Rob0.3.26-lapack/bin/Rscript.exe"
if [ -x "$OBR" ]; then
  "$OBR" dev/parity4-runtest.R base frmtmb tests/testthat/test-xbeta-zibb-hurdle-cum.R \
    > dev/parity4-out/ob-0.3.26-base-xbeta.log 2>&1
  grep "lib:\|RESULT\|WARNING" dev/parity4-out/ob-0.3.26-base-xbeta.log | cut -c1-300
else
  stamp "no OpenBLAS R at $OBR"
fi
stamp "5 core files"
LIST=dev/parity4-out/jobs-core.lst
: > "$LIST"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$LIST"; done
bash dev/release/run-par.sh parity4-core2 "$LIST" 2 > dev/parity4-out/drv2-core.log 2>&1
tail -n 1 dev/release/parity4-core2.log
grep "^RESULT" dev/release/parity4-core2.log | grep -v "fail=0 err=0" || true
stamp "6 R CMD check core"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
export R_LIBS="$LIB;$RELLIB;$UL"
stray=$(find . -path ./dev -prune -o \( -name "testthat-problems.rds" \
  -o -name "_problems" -o -name "Rplots.pdf" -o -name "*.Rcheck" \) -print)
if [ -n "$stray" ]; then stamp "STRAY FILES before the build:"; echo "$stray"; fi
CK="$WT/dev/parity4-check2"
rm -rf "$CK"; mkdir -p "$CK"
cd "$CK" || exit 1
"$RB" CMD build "$WT" > build-core.log 2>&1 || stamp "core build failed"
T=$(ls frmtmb_*.tar.gz 2>/dev/null | head -1)
[ -n "$T" ] && "$RB" CMD check --as-cran "$CK/$T" > check-core.log 2>&1
grep "^Status" check-core.log || tail -n 5 check-core.log
cd "$WT"
rm -rf "$WT/dev/ciharden-out"
stamp "DRIVER2 DONE"
