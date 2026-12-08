#!/bin/bash
# Lane slopes2: roxygenise and install core into the lane library.
# Usage: bash dev/slopes2-install.sh <tag>
cd /c/Users/adf44/source/r/frmtmb-wt-slopes2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin"
"$R/Rscript.exe" dev/slopes2-rox.R > dev/slopes2-log/rox-$1.log 2>&1
"$R/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-slopes2-lib --no-multiarch . > dev/slopes2-log/install-$1.log 2>&1
echo "INSTALL $1 exit $?"
