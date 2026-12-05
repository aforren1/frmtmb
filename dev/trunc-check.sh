#!/usr/bin/env bash
# Lane trunc: R CMD build and R CMD check --as-cran, inside
# dev/trunc-check/, for core and frmtmb.sample, one after the other.
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
PANDOC="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export RSTUDIO_PANDOC="C:\\Program Files\\RStudio\\resources\\app\\bin\\quarto\\bin\\tools"
export PATH="$PANDOC:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export NOT_CRAN=false
export R_LIBS="C:/Users/adf44/source/r/wt-trunc-lib;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
CK="$ROOT/dev/trunc-check"
rm -rf "$CK"; mkdir -p "$CK"; cd "$CK"
for p in "$ROOT" "$ROOT/extensions/frmtmb.sample"; do
  echo "== build $(basename "$p")"
  "$R" CMD build "$p" 2>&1 | tail -3
done
for t in frmtmb_*.tar.gz frmtmb.sample_*.tar.gz; do
  echo "== check $t"
  "$R" CMD check --as-cran "$t" 2>&1 | tail -25
done
