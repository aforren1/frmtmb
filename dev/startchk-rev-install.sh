#!/usr/bin/env bash
# Reviewer: install the worktree's core (as is, no roxygen) into the review lib, from a copy.
set -e
SRC=/c/Users/adf44/source/r/frmtmb-wt-startchk
TMP=/c/Users/adf44/AppData/Local/Temp/2/claude/s/890528857052/scratchpad/revpkg/frmtmb
rm -rf "$TMP"; mkdir -p "$TMP"
cp -r "$SRC"/DESCRIPTION "$SRC"/NAMESPACE "$SRC"/R "$SRC"/man "$SRC"/inst "$SRC"/data "$TMP"/
cp "$SRC"/.Rbuildignore "$TMP"/ 2>/dev/null || true
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin"
R_LIBS="C:/Users/adf44/source/r/wt-startchk-rev-lib;C:/Users/adf44/source/r/rellib-r31;C:/Users/adf44/AppData/Local/R/win-library/4.6" \
  "$R/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-startchk-rev-lib --no-multiarch --no-test-load "$TMP" 2>&1 | tail -8
