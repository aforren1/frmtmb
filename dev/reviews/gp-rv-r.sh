#!/usr/bin/env bash
# Reviewer of lane gp: run one R script with the lane's environment.
# Usage: bash dev/reviews/gp-rv-r.sh <script.R> <log> [args...]
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-gp
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$WT/dev/stan-cache
export NOT_CRAN=true
export R_PARALLEL_PORT=${R_PARALLEL_PORT:-$((11900 + RANDOM % 100))}
s=$1; log=$2; shift 2
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$s" "$@" > "$log" 2>&1
echo "EXIT $? $s" >> "$log"
