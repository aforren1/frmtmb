#!/usr/bin/env bash
# Lane slopecenter: install the worktree into the lane library.
# Usage: bash dev/slopecenter-install.sh <tag>
WT=/c/Users/adf44/source/r/frmtmb-wt-slopecenter
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="C:/Users/adf44/source/r/wt-slopecenter-lib;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
cd "$WT" || exit 1
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --no-multiarch \
  --library=C:/Users/adf44/source/r/wt-slopecenter-lib . \
  > dev/slopecenter-log/install-$1.log 2>&1
tail -1 dev/slopecenter-log/install-$1.log
