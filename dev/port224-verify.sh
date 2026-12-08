#!/usr/bin/env bash
# Lane port224's verification of its core change (the count trunc()
# edges in whole numbers), one detached driver, two R processes at most:
#   1. every test file of core and the eight extensions, one file per
#      process, gated tier (NOT_CRAN, FRMTMB_BRMS_FIT_TESTS)
#   2. the same, plain tier (NOT_CRAN)
#   3. the files that use trunc() (core and extensions), gated, under
#      R copies whose BLAS and LAPACK are OpenBLAS 0.3.26 and 0.3.32
#   4. every suite in one session, three orders, gated
#   5. R CMD check --as-cran of frmtmb, in dev/port224-check/
# The job lists are built from the test directories when the phase
# starts. Logs: dev/port224-tests/, dev/port224-log/verify-*.txt.
#   nohup bash dev/port224-verify.sh > dev/port224-log/verify.txt 2>&1 &
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT" || exit 1
L="$ROOT/dev/port224-log"
T="$ROOT/dev/port224-tests"
mkdir -p "$L" "$T"
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-port224-lib"
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export GIT_OPTIONAL_LOCKS=0
echo $$ > "$L/verify.pid"
echo "VERIFY START $(date '+%F %T') pid $$"

list_all() {
  for f in tests/testthat/test-*.R; do echo "frmtmb $f"; done
  for d in extensions/*/; do
    p=$(basename "$d")
    for f in "$d"tests/testthat/test-*.R; do echo "$p ${f#./}"; done
  done
}
list_all | sed 's#extensions//#extensions/#' > "$T/jobs-all.txt"
echo "jobs: $(wc -l < "$T/jobs-all.txt") files"

echo "== 1. gated per file $(date '+%F %T')"
( export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true R_PARALLEL_PORT=11225
  bash dev/port224-run-par.sh gated "$T/jobs-all.txt" 2 )
echo "== 2. plain per file $(date '+%F %T')"
( export NOT_CRAN=true R_PARALLEL_PORT=11226
  unset FRMTMB_BRMS_FIT_TESTS
  bash dev/port224-run-par.sh plain "$T/jobs-all.txt" 2 )

echo "== 3. OpenBLAS $(date '+%F %T')"
grep -l "trunc(" $(cut -d' ' -f2 "$T/jobs-all.txt") > "$T/trunc-files.txt"
awk 'NR == FNR { keep[$0] = 1; next } ($2 in keep)' "$T/trunc-files.txt" "$T/jobs-all.txt" > "$T/jobs-trunc.txt"
echo "trunc jobs: $(wc -l < "$T/jobs-trunc.txt")"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh "$v" lapack > "$L/verify-openblas-$v.txt" 2>&1
  echo "openblas $v build exit $?"
  tail -3 "$L/verify-openblas-$v.txt"
  ( export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true R_PARALLEL_PORT=11227
    export PORT224_RS="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe"
    bash dev/port224-run-par.sh "ob$v" "$T/jobs-trunc.txt" 2 )
done
rm -rf "$ROOT/dev/ciharden-out"
echo "ciharden-out removed: $([ -d "$ROOT/dev/ciharden-out" ] && echo no || echo yes)"

echo "== 4. sessions $(date '+%F %T')"
( export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true R_PARALLEL_PORT=11228
  bash dev/port224-run-sessions.sh gsess 2 )

echo "== 5. R CMD check $(date '+%F %T')"
C="$ROOT/dev/port224-check"
rm -rf "$C"; mkdir -p "$C"
(
  cd "$C" || exit 1
  PANDOC="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
  export RSTUDIO_PANDOC="C:\\Program Files\\RStudio\\resources\\app\\bin\\quarto\\bin\\tools"
  export PATH="$PANDOC:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
  export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
  export R_LIBS="C:/Users/adf44/source/r/wt-port224-lib;C:/Users/adf44/source/r/rellib-r27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
  unset NOT_CRAN FRMTMB_BRMS_FIT_TESTS
  R="/c/Program Files/R/R-4.6.1/bin/R.exe"
  "$R" CMD build "$ROOT" > "$L/verify-build.txt" 2>&1
  echo "build exit $?"
  tb=$(ls frmtmb_*.tar.gz | head -1)
  "$R" CMD check --as-cran "$tb" > "$L/verify-check.txt" 2>&1
  echo "check exit $?"
  grep -h "^Status" "$L/verify-check.txt"
)
for t in gated plain ob0.3.26 ob0.3.32 gsess; do
  echo "-- $t: $(tail -1 "$T/$t.log" 2>/dev/null)"
done
echo "VERIFY DRIVER END $(date '+%F %T')"
