#!/bin/sh
# M1(a): install the scratch merge of lanes certlow and runoff into a
# scratch library, ahead of the lane library for the extensions
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
LIB=C:/Users/adf44/source/r/frmtmb-wt-certlow/dev/certlow-merge-lib
mkdir -p $LIB
export R_LIBS="$LIB;C:/Users/adf44/source/r/wt-certlow-lib;C:/Users/adf44/source/r/rellib-r31;C:/Users/adf44/AppData/Local/R/win-library/4.6"
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library=$LIB --no-multiarch C:/Users/adf44/source/r/frmtmb-wt-certlow/dev/certlow-merge-pkg || exit 1
echo INSTALL-DONE
