#!/bin/sh
# roxygenise and install core (and the extensions named as arguments)
# into the lane library, one R process at a time
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin"
WT=C:/Users/adf44/source/r/frmtmb-wt-certlow
LIB=C:/Users/adf44/source/r/wt-certlow-lib
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r31;C:/Users/adf44/AppData/Local/R/win-library/4.6"
if [ "$1" != "--ext-only" ]; then
  "$R/Rscript.exe" $WT/dev/certlow-roxy.R || exit 1
  "$R/R.exe" CMD INSTALL --library=$LIB --no-multiarch $WT || exit 1
else
  shift
fi
for e in "$@"; do
  "$R/Rscript.exe" $WT/dev/certlow-roxy.R extensions/$e || exit 1
  "$R/R.exe" CMD INSTALL --library=$LIB --no-multiarch $WT/extensions/$e || exit 1
done
echo INSTALL-DONE
