#!/usr/bin/env bash
# Installs core from the worktree into the lane's library.
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="C:/Users/adf44/source/r/wt-olre-lib;C:/Users/adf44/source/r/rellib-r31;C:/Users/adf44/AppData/Local/R/win-library/4.6"
cd C:/Users/adf44/source/r
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-olre-lib --no-multiarch frmtmb-wt-olre
