#!/usr/bin/env bash
# Lane flat: roxygenise core and install it into the lane library.
cd /c/Users/adf44/source/r/frmtmb-wt-flat || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin"
"$R/Rscript.exe" dev/flat-roxy.R || exit 1
"$R/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-flat-lib --no-multiarch . 2>&1 | tail -5
