#!/usr/bin/env bash
# Lane routeb: run one R script from the tree, Rtools at the end of PATH.
# Usage: bash dev/routeb-r.sh <log> <script.R> [args...]
cd /c/Users/adf44/source/r/frmtmb-wt-routeb || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_STAN_CACHE=/c/Users/adf44/source/r/frmtmb-wt-routeb/dev/stan-cache
log=$1
shift
mkdir -p "$(dirname "$log")"
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$@" > "$log" 2>&1
echo "exit $?" >> "$log"
