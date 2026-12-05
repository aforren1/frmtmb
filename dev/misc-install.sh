#!/bin/bash
# roxygenise and install lane misc's core into wt-misc-lib
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="C:/Users/adf44/source/r/wt-misc-lib;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25;C:/Users/adf44/AppData/Local/R/win-library/4.6"
cd /c/Users/adf44/source/r/frmtmb-wt-misc
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/misc-roxy.R || exit 1
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-misc-lib --no-multiarch . || exit 1
echo INSTALL DONE
