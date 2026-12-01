#!/usr/bin/env bash
# Lane quadanchor: roxygenise core and install it into the lane library.
#   bash dev/quadanchor-install.sh [extension...]
set -eu
WT=/c/Users/adf44/source/r/frmtmb-wt-quadanchor
LIB=C:/Users/adf44/source/r/wt-quadanchor-lib
cd "$WT"
PATH=$(printf '%s' "$PATH" | tr ':' '\n' | grep -vi rtools | paste -sd:)
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin"
"$R/Rscript.exe" -e ".libPaths(c('$LIB', 'C:/Users/adf44/source/r/rellib-r23', 'C:/Users/adf44/AppData/Local/R/win-library/4.6')); roxygen2::roxygenise('C:/Users/adf44/source/r/frmtmb-wt-quadanchor')"
"$R/R.exe" CMD INSTALL --library="$LIB" --no-multiarch C:/Users/adf44/source/r/frmtmb-wt-quadanchor
for e in "$@"; do
  "$R/R.exe" CMD INSTALL --library="$LIB" --no-multiarch "C:/Users/adf44/source/r/frmtmb-wt-quadanchor/extensions/$e"
done
