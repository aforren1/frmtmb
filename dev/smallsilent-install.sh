#!/usr/bin/env bash
# Lane smallsilent: roxygenise and install core (default) or the named
# extension into the lane library.
#   bash dev/smallsilent-install.sh [extensions/<pkg>]
set -e
WT=C:/Users/adf44/source/r/frmtmb-wt-smallsilent
LIB=C:/Users/adf44/source/r/wt-smallsilent-lib
RBIN="/c/Program Files/R/R-4.6.1/bin"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6"
TARGET="$WT"
if [ -n "$1" ]; then TARGET="$WT/$1"; fi
"$RBIN/Rscript.exe" "$WT/dev/smallsilent-roxy.R" $1
"$RBIN/R.exe" CMD INSTALL --library="$LIB" --no-multiarch "$TARGET"
