#!/usr/bin/env bash
# Lane gpby (round of 2026-12-03): R CMD build and check --as-cran of
# core, inside dev/gpby-r87-check/, with the lane's libraries.
#   bash dev/gpby-r87-check.sh
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-gpby
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
OUT="$ROOT/dev/gpby-r87-check"
rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export R_LIBS="C:/Users/adf44/source/r/wt-gpby-lib;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
unset NOT_CRAN FRMTMB_BRMS_FIT_TESTS
"$R" CMD build "$ROOT" > build.log 2>&1
tgz=$(ls frmtmb_*.tar.gz | head -1)
"$R" CMD check --as-cran "$tgz" > check.log 2>&1
echo "CHECK core: $(grep -E '^Status' check.log)"
