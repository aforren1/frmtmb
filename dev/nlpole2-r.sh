#!/bin/bash
# Run one R script of lane nlpole2 from the worktree root: nlpole2-r.sh <log> <script> [args]
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
log="$1"; shift
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$@" > "$log" 2>&1
echo "EXIT $? $log"
