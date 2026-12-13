#!/usr/bin/env bash
# Lane sedrop: roxygenise core and install it into the lane library.
cd /c/Users/adf44/source/r/frmtmb-wt-sedrop || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin"
"$R/Rscript.exe" dev/sedrop-roxy.R || exit 1
"$R/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-sedrop-lib --no-multiarch . 2>&1 | tail -5
