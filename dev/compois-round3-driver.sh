#!/usr/bin/env bash
# Lane compois, third pass (compois() is the mean form again; brms's mode
# form is brmsfamily("com_poisson") alone): the files that read either
# COM-Poisson family, the family registry or the compat table, one R
# process each, gated, two at a time; the COM-Poisson files under
# OpenBLAS 0.3.26 and 0.3.32 with LAPACK; then R CMD check --as-cran of
# frmtmb and frmtmb.sample in dev/compois-check3/.
#
#   nohup bash dev/compois-round3-driver.sh > dev/compois-out/round3-driver.txt 2>&1 &
#
# The job list is dev/compois-out/round3.jobs. The last line is
# "COMPOIS ROUND3 DONE".
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
OUTD="$ROOT/dev/compois-out"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true COMPOIS_ARM=after
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
echo "START $(date)"
bash dev/compois-par.sh round3 "$OUTD/round3.jobs" 2

ob_jobs="$OUTD/openblas3.jobs"
{
  for f in test-compois test-com-poisson test-cdfs test-cens-windows \
           test-tmb-examples test-simulate-density; do
    echo "frmtmb tests/testthat/$f.R"
  done
} > "$ob_jobs"
for v in 0.3.26 0.3.32; do
  echo "== OpenBLAS $v lapack $(date)"
  if bash dev/ciharden-openblas.sh "$v" lapack \
      > "$OUTD/openblas3-build-$v.txt" 2>&1; then
    COMPOIS_RS="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe" \
      bash dev/compois-par.sh "ob3-$v" "$ob_jobs" 2
  else
    echo "OpenBLAS $v build FAILED"; tail -5 "$OUTD/openblas3-build-$v.txt"
  fi
done
rm -rf "$ROOT/dev/ciharden-out"

echo "== check $(date)"
unset FRMTMB_BRMS_FIT_TESTS
CK="$ROOT/dev/compois-check3"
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
echo "COMPOIS ROUND3 DONE $(date)"
