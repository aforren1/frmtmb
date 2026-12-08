#!/bin/bash
# Lane gpjoint (round of 2026-12-05): run one R script with this lane's
# environment, writing its output to a log.
#   bash dev/gpjoint-run.sh <log> <script> [args...]
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER="C:/Users/adf44/Documents/.R/Makevars.win"
export FRMTMB_STAN_CACHE="C:/Users/adf44/source/r/frmtmb-wt-gpjoint/dev/stan-cache"
export NOT_CRAN=true
log="$1"; shift
mkdir -p "$(dirname "$log")"
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$@" > "$log" 2>&1
echo "EXIT $? $(date +%H:%M:%S)" >> "$log"
