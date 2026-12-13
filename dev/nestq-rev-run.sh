#!/bin/sh
# Reviewer of lane nestq: run one R script from the worktree root with
# Rtools at the END of PATH. Usage: sh dev/nestq-rev-run.sh <script.R> <log>
cd /c/Users/adf44/source/r/frmtmb-wt-nestq || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
s="$1"; log="$2"; shift 2
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$s" "$@" > "$log" 2>&1
echo "exit $?" >> "$log"
