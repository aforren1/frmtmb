#!/usr/bin/env bash
# Lane aldglobal: one test file in one R process, through
# dev/release/run-tests.R, on the lane library (lane) or rellib-r23
# alone (base); output to dev/aldglobal-out/<log>.
#   bash dev/aldglobal-test.sh <lane|base> <package> <test file> <log>
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-aldglobal
cd "$ROOT"
arm="$1"; pkg="$2"; file="$3"; log="$4"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
if [ "$arm" = lane ]; then
  export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-aldglobal-lib
else
  unset FRMTMB_RELLIB
fi
: "${TMP:?TMP is unset}"
mkdir -p dev/aldglobal-out
"$RS" dev/release/run-tests.R "$pkg" "$file" > "dev/aldglobal-out/$log" 2>&1
grep -E "^lib:|^RESULT" "dev/aldglobal-out/$log"
