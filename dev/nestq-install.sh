#!/bin/sh
# Lane nestq: roxygenise and install core into the lane library.
# Usage: sh dev/nestq-install.sh <log>
cd /c/Users/adf44/source/r/frmtmb-wt-nestq || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
log="$1"
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/nestq-roxy.R > "$log" 2>&1
echo "roxy exit $?" >> "$log"
export R_LIBS="C:/Users/adf44/source/r/wt-nestq-lib;C:/Users/adf44/source/r/rellib-r29;C:/Users/adf44/AppData/Local/R/win-library/4.6"
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-nestq-lib --no-multiarch . >> "$log" 2>&1
echo "install exit $?" >> "$log"
