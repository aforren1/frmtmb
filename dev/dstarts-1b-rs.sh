#!/usr/bin/env bash
# Runs one R script with Rtools at the end of PATH (as the corpus's
# rscript.sh): bash dev/dstarts-1b-rs.sh <script> [args]
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
exec "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$@"
