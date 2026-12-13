#!/usr/bin/env bash
# run one R script with R 4.6.1 and Rtools at the end of PATH
# usage: dev/sedrop-rev-run.sh script.R [args...]
export PATH="/c/Program Files/R/R-4.6.1/bin:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
cd /c/Users/adf44/source/r/frmtmb-wt-sedrop
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$@"
