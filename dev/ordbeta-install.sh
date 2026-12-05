#!/usr/bin/env bash
# Lane ordbeta: roxygenise and install core (and the named extensions)
# into the lane library. Usage: bash dev/ordbeta-install.sh [ext ...]
set -u
WT=/c/Users/adf44/source/r/frmtmb-wt-ordbeta
LIB=C:/Users/adf44/source/r/wt-ordbeta-lib
export PATH="/c/Program Files/R/R-4.6.1/bin:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25;C:/Users/adf44/AppData/Local/R/win-library/4.6"
cd "$WT"
for p in . "$@"; do
  dir="$WT"
  [ "$p" != "." ] && dir="$WT/extensions/$p"
  "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/ordbeta-roxy.R "$dir" || exit 1
  "/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library="$LIB" --no-multiarch "$dir" || exit 1
done
echo "INSTALL DONE"
