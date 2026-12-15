#!/usr/bin/env bash
# Roxygenise core and install it into the lane library.
set -e
WT=C:/Users/adf44/source/r/frmtmb-wt-runoff
LIB=C:/Users/adf44/source/r/wt-runoff-lib
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r31;C:/Users/adf44/AppData/Local/R/win-library/4.6"
cd "$WT"
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/runoff-roxy.R "$WT"
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library="$LIB" --no-multiarch "$WT"
echo "BUILD DONE"
