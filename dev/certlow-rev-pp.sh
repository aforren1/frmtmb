#!/usr/bin/env bash
# Reviewer (re-review): one probe script on a build. Usage: certlow-rev-pp.sh <script> <rev|base> <out>
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
cd C:/Users/adf44/source/r/frmtmb-wt-certlow
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$1" "$2" > "$3" 2>&1
echo "EXIT $?" >> "$3"
