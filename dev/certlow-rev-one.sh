#!/usr/bin/env bash
# Reviewer: one test file. Usage: certlow-rev-one.sh <rev|base> <pkg> <file> <out> [notrace]
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
exec "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" C:/Users/adf44/source/r/frmtmb-wt-certlow/dev/certlow-rev-run.R "$@"
