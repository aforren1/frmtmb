#!/usr/bin/env bash
# Lane port224's fix round after the review of 2026-12-06, one detached
# driver, at most two R processes:
#   1. roxygenise and install core into the lane library
#   2. test-cens-trunc.R on the lane build and on rellib-r27 (before)
#   3. the ported suite: record, verdicts, ledger, generator, a second
#      generator run that must reproduce, gated and plain tiers, and the
#      log_lik and posterior_predict tiers on rellib-r27
#   4. test-cens-trunc.R under OpenBLAS 0.3.26 and 0.3.32 with LAPACK
#   5. core's plain tier, one file per process
#   6. R CMD check --as-cran of core
#   bash dev/port224-verify2.sh > dev/port224-log/verify2.txt 2>&1
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT" || exit 1
L="$ROOT/dev/port224-log"
T="$ROOT/dev/port224-tests"
mkdir -p "$L" "$T"
echo $$ > "$L/verify2.pid"
echo "VERIFY2 START $(date '+%F %T') pid $$"
. dev/port224-env.sh
R="/c/Program Files/R/R-4.6.1/bin/R.exe"

echo "== 1. roxygenise and install $(date '+%F %T')"
"$RS" dev/port224-roxy.R > "$L/v2-roxy.txt" 2>&1
echo "roxygen exit $?"; grep "moved" "$L/v2-roxy.txt"
"$R" CMD INSTALL --library=C:/Users/adf44/source/r/wt-port224-lib \
  --no-multiarch . > "$L/v2-install.txt" 2>&1
echo "install exit $?"; tail -1 "$L/v2-install.txt"

echo "== 2. test-cens-trunc.R $(date '+%F %T')"
for arm in after before; do
  "$RS" dev/port224-testfile.R frmtmb tests/testthat/test-cens-trunc.R \
    "$arm" > "$L/v2-cens-trunc-$arm.txt" 2>&1
  grep -h "^lib:\|^RESULT" "$L/v2-cens-trunc-$arm.txt"
done

echo "== 3. ported suite $(date '+%F %T')"
sh dev/port224-record.sh record > "$L/v2-record.txt" 2>&1
grep -h "^RESULT\|^lib:" "$L/v2-record.txt"
sh dev/port224-port.sh v6 > "$L/v2-port.txt" 2>&1
grep -v "^SAME\|^DIFFERS\|^NEW" "$L/v2-port.txt"

echo "== 4. OpenBLAS $(date '+%F %T')"
echo "frmtmb tests/testthat/test-cens-trunc.R" > "$T/jobs-changed.txt"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh "$v" lapack > "$L/v2-openblas-$v.txt" 2>&1
  echo "openblas $v build exit $?"
  ( export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-port224-lib"
    export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true R_PARALLEL_PORT=11231
    export PORT224_RS="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe"
    bash dev/port224-run-par.sh "v2ob$v" "$T/jobs-changed.txt" 1 )
  grep -h "^RESULT\|^lib:" "$T/v2ob$v-files/"*.txt
done
( export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-port224-lib"
  export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true R_PARALLEL_PORT=11232
  bash dev/port224-run-par.sh v2ref "$T/jobs-changed.txt" 1 )
grep -h "^RESULT\|^lib:" "$T/v2ref-files/"*.txt
rm -rf "$ROOT/dev/ciharden-out"
echo "ciharden-out removed: $([ -d "$ROOT/dev/ciharden-out" ] && echo no || echo yes)"

echo "== 5. core plain tier $(date '+%F %T')"
for f in tests/testthat/test-*.R; do echo "frmtmb $f"; done > "$T/jobs-core.txt"
echo "core jobs: $(wc -l < "$T/jobs-core.txt")"
( export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-port224-lib"
  export NOT_CRAN=true R_PARALLEL_PORT=11233
  unset FRMTMB_BRMS_FIT_TESTS
  bash dev/port224-run-par.sh v2plain "$T/jobs-core.txt" 2 )

echo "== 6. R CMD check $(date '+%F %T')"
C="$ROOT/dev/port224-check"
rm -rf "$C"; mkdir -p "$C"
(
  cd "$C" || exit 1
  PANDOC="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
  export RSTUDIO_PANDOC="C:\\Program Files\\RStudio\\resources\\app\\bin\\quarto\\bin\\tools"
  export PATH="$PANDOC:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
  export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
  export R_LIBS="C:/Users/adf44/source/r/wt-port224-lib;C:/Users/adf44/source/r/rellib-r27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
  unset NOT_CRAN FRMTMB_BRMS_FIT_TESTS
  "$R" CMD build "$ROOT" > "$L/v2-build.txt" 2>&1
  echo "build exit $?"
  tb=$(ls frmtmb_*.tar.gz | head -1)
  "$R" CMD check --as-cran "$tb" > "$L/v2-check.txt" 2>&1
  echo "check exit $?"
  grep -h "^Status" "$L/v2-check.txt"
)
echo "-- v2plain: $(tail -1 "$T/v2plain.log" 2>/dev/null)"
echo "VERIFY2 DRIVER END $(date '+%F %T')"
