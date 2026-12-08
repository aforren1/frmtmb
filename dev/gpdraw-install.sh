#!/usr/bin/env bash
# Lane gpdraw: roxygenise and install core into the lane's private library.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin"
"$R/Rscript.exe" dev/gpdraw-roxy.R
"$R/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-gpdraw-lib \
  --no-multiarch . 2>&1 | tail -3
echo "INSTALL DONE"
