#!/usr/bin/env bash
# Lane gp: roxygenise and install a package tree into the lane library.
# Usage: bash dev/gp-install.sh <tree> <log>
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-gp
LIB=C:/Users/adf44/source/r/wt-gp-lib
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6"
tree=$1; log=$2
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" $WT/dev/gp-roxy.R "$tree" > "$log" 2>&1
echo "ROXY EXIT $?" >> "$log"
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library=$LIB --no-multiarch "$tree" >> "$log" 2>&1
echo "INSTALL EXIT $?" >> "$log"
