#!/bin/bash
# Roxygenise and install lane nlpole2's core into its private library.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/nlpole2-roxy.R > dev/nlpole2-out/roxy.txt 2>&1
tail -2 dev/nlpole2-out/roxy.txt
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library=C:/Users/adf44/source/r/wt-nlpole2-lib --no-multiarch . > dev/nlpole2-out/install.txt 2>&1
echo "INSTALL EXIT $?"; tail -2 dev/nlpole2-out/install.txt
