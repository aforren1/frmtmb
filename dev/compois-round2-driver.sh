#!/usr/bin/env bash
# Lane compois, second pass (compois2() added): the files that read the
# com_poisson families, the family registry or the compat table, one R
# process each, gated, two at a time; then R CMD check --as-cran of
# frmtmb and frmtmb.sample in dev/compois-check2/.
#
#   nohup bash dev/compois-round2-driver.sh > dev/compois-out/round2-driver.txt 2>&1 &
#
# The job list is dev/compois-out/round2.jobs. The last line is
# "COMPOIS ROUND2 DONE".
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true COMPOIS_ARM=after
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
echo "START $(date)"
bash dev/compois-par.sh round2 dev/compois-out/round2.jobs 2

echo "== check $(date)"
unset FRMTMB_BRMS_FIT_TESTS
CK="$ROOT/dev/compois-check2"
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
echo "COMPOIS ROUND2 DONE $(date)"
