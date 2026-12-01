#!/bin/bash
# Lane smoothsd: roxygenise the worktree and install it into the lane's
# library, logs in dev/smoothsd-out/.
cd /c/Users/adf44/source/r/frmtmb-wt-smoothsd
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/smoothsd-install.R \
  > dev/smoothsd-out/roxy5.txt 2>&1
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL \
  --library=C:/Users/adf44/source/r/wt-smoothsd-lib --no-multiarch . \
  > dev/smoothsd-out/install.txt 2>&1
tail -n 1 dev/smoothsd-out/install.txt
