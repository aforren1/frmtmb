#!/usr/bin/env bash
# Lane compois: the final verification, one step after another, at most
# two R processes at a time.
#
#   nohup bash dev/compois-final-driver.sh > dev/compois-out/final-driver.txt 2>&1 &
#
# 1. OpenBLAS 0.3.26 and 0.3.32 with LAPACK (dev/ciharden-openblas.sh):
#    the com_poisson test files on each, then dev/ciharden-out/ removed.
# 2. Every test file of core and the eight extensions, one R process
#    each, gated (dev/compois-par.sh, tier "all"); the job list is built
#    from the test directories here.
# 3. Each suite in one session, three orders (dev/compois-sessions.sh).
# 4. R CMD check --as-cran of frmtmb and frmtmb.sample in
#    dev/compois-check/.
# The last line is "COMPOIS FINAL DONE".
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
OUTD="$ROOT/dev/compois-out"
mkdir -p "$OUTD"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true COMPOIS_ARM=after
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
echo "START $(date)"

# 1. OpenBLAS
ob_jobs="$OUTD/openblas.jobs"
{
  for f in test-compois test-cdfs test-cens-windows test-tmb-examples \
           test-families test-simulate-density; do
    echo "frmtmb tests/testthat/$f.R"
  done
} > "$ob_jobs"
for v in 0.3.26 0.3.32; do
  echo "== OpenBLAS $v lapack $(date)"
  if bash dev/ciharden-openblas.sh "$v" lapack \
      > "$OUTD/openblas-build-$v.txt" 2>&1; then
    COMPOIS_RS="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe" \
      bash dev/compois-par.sh "ob$v" "$ob_jobs" 2
  else
    echo "OpenBLAS $v build FAILED"; tail -5 "$OUTD/openblas-build-$v.txt"
  fi
done
rm -rf "$ROOT/dev/ciharden-out"

# 2. every file, one process each
all_jobs="$OUTD/all.jobs"
{
  for f in tests/testthat/test-*.R; do echo "frmtmb $f"; done
  for d in extensions/*/; do
    p=$(basename "$d")
    for f in "$d"tests/testthat/test-*.R; do echo "$p ${f#./}"; done
  done
} > "$all_jobs"
echo "== suite: $(wc -l < "$all_jobs") files $(date)"
bash dev/compois-par.sh all "$all_jobs" 2

# 3. sessions
echo "== sessions $(date)"
bash dev/compois-sessions.sh sess 2

# 4. R CMD check, ungated, as the release's run-check.ps1 runs it
echo "== check $(date)"
unset FRMTMB_BRMS_FIT_TESTS
CK="$ROOT/dev/compois-check"
rm -rf "$CK"; mkdir -p "$CK"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
export R_LIBS="C:/Users/adf44/source/r/wt-compois-lib;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export RSTUDIO_PANDOC="C:\\Program Files\\RStudio\\resources\\app\\bin\\quarto\\bin\\tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
for p in "$ROOT" "$ROOT/extensions/frmtmb.sample"; do
  n=$(basename "$p")
  [ "$n" = frmtmb-wt-compois ] && n=frmtmb
  mkdir -p "$CK/$n"
  ( cd "$CK/$n" && "$R" CMD build "$p" > build.txt 2>&1 &&
    "$R" CMD check --as-cran "$(ls -t ./*.tar.gz | head -1)" \
      > check.txt 2>&1 )
  echo "CHECK $n: $(grep -a '^Status:' "$CK/$n/check.txt" 2>/dev/null ||
                    echo 'no Status line')"
done
echo "COMPOIS FINAL DONE $(date)"
