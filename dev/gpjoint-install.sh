#!/bin/bash
# Lane gpjoint: roxygenise and install core into the lane library.
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/gpjoint-install.R || exit 1
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-gpjoint-lib --no-multiarch . || exit 1
echo INSTALL OK
