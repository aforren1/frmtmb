#!/usr/bin/env bash
# Lane slopes2: R CMD build and R CMD check --as-cran of core, inside
# dev/slopes2-check/, against the lane library, then rellib-r27, then the
# user library.
# Usage: bash dev/slopes2-check.sh
WT=/c/Users/adf44/source/r/frmtmb-wt-slopes2
OUT="$WT/dev/slopes2-check"
R="/c/Program Files/R/R-4.6.1/bin"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export R_LIBS="C:/Users/adf44/source/r/wt-slopes2-lib;C:/Users/adf44/source/r/rellib-r27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
# a caller's test switches would run the gated fits
unset NOT_CRAN FRMTMB_BRMS_FIT_TESTS FRMTMB_DRMTMB_FIT_TESTS FRMTMB_RELLIB
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT" || exit 1
"$R/R.exe" CMD build "$WT" > build.log 2>&1 || { echo "build failed"; exit 1; }
tb=$(ls frmtmb_*.tar.gz)
"$R/R.exe" CMD check --as-cran "$tb" > check.log 2>&1
grep -a "^Status" check.log
