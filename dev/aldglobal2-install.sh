#!/usr/bin/env bash
# Lane aldglobal2: roxygenise and install core into the lane library.
#   bash dev/aldglobal2-install.sh > dev/aldglobal2-out/install.txt 2>&1
set -e
WT=/c/Users/adf44/source/r/frmtmb-wt-aldglobal2
LIB=C:/Users/adf44/source/r/wt-aldglobal2-lib
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
cd "$WT"
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/aldglobal2-roxy.R
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library="$LIB" --no-multiarch "$WT"
echo "INSTALL DONE"
