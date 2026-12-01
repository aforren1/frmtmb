#!/bin/bash
# Lane smoothsd: run one lane script with the lane's PATH and arm.
# Usage: bash dev/smoothsd-run.sh <out> <script> [args...]
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
cd /c/Users/adf44/source/r/frmtmb-wt-smoothsd
out=$1; shift
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$@" 2>&1 | grep -v "Gu & W" > "$out"
