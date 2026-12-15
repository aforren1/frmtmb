#!/bin/sh
# Reviewer: install the worktree's frmtmb and frmtmb.spatial into the review library
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin"
WT=C:/Users/adf44/source/r/frmtmb-wt-certlow
LIB=C:/Users/adf44/source/r/wt-certlow-rev-lib
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r31;C:/Users/adf44/AppData/Local/R/win-library/4.6"
"$R/R.exe" CMD INSTALL --library=$LIB --no-multiarch --no-test-load $WT || exit 1
"$R/R.exe" CMD INSTALL --library=$LIB --no-multiarch $WT/extensions/frmtmb.spatial || exit 1
echo INSTALL-DONE
