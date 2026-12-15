#!/usr/bin/env bash
# Lane startchk: roxygenise core and install it into the lane library.
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin"
"$R/Rscript.exe" dev/startchk-roxy.R 2>&1 | tail -5 || exit 1
R_LIBS="C:/Users/adf44/source/r/wt-startchk-lib;C:/Users/adf44/source/r/rellib-r31;C:/Users/adf44/AppData/Local/R/win-library/4.6" \
  "$R/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-startchk-lib --no-multiarch . 2>&1 | tail -5
