#!/bin/bash
# Lane gpby (round of 2026-12-03): roxygenise and install core (and the
# extensions named as arguments) into the lane's private library.
#   bash dev/gpby-r87-install.sh [extension ...]
cd /c/Users/adf44/source/r/frmtmb-wt-gpby || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="C:/Users/adf44/source/r/wt-gpby-lib;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25;C:/Users/adf44/AppData/Local/R/win-library/4.6"
R="/c/Program Files/R/R-4.6.1/bin"
"$R/Rscript.exe" dev/gpby-r87-roxy.R || exit 1
"$R/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-gpby-lib \
  --no-multiarch . || exit 1
for e in "$@"; do
  "$R/Rscript.exe" dev/gpby-r87-roxy.R "C:/Users/adf44/source/r/frmtmb-wt-gpby/extensions/$e" || exit 1
  "$R/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-gpby-lib \
    --no-multiarch "extensions/$e" || exit 1
done
echo "INSTALL DONE"
