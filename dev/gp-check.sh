#!/usr/bin/env bash
# Lane gp: R CMD build and R CMD check --as-cran of core, inside
# dev/gp-check/. Usage: bash dev/gp-check.sh
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-gp
OUT=$WT/dev/gp-check
LIB=C:/Users/adf44/source/r/wt-gp-lib
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD build "$WT" > build.txt 2>&1
echo "BUILD EXIT $?" >> build.txt
tb=$(ls frmtmb_*.tar.gz | head -1)
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD check --as-cran "$tb" > check.txt 2>&1
echo "CHECK EXIT $?" >> check.txt
