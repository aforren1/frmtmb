#!/bin/bash
# Lane routeb: roxygenise and install core into the lane library.
# Usage: bash dev/routeb-install.sh <tag>
cd /c/Users/adf44/source/r/frmtmb-wt-routeb || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin"
"$R/Rscript.exe" dev/routeb-rox.R > dev/routeb-log/rox-$1.log 2>&1
"$R/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-routeb-lib --no-multiarch . > dev/routeb-log/install-$1.log 2>&1
echo "INSTALL $1 exit $?"
