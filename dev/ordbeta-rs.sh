#!/usr/bin/env bash
# Lane ordbeta: run one R script with the lane's environment.
# Usage: bash dev/ordbeta-rs.sh <script.R> <log> [args...]
script="$1"; log="$2"; shift 2
export PATH="/c/Program Files/R/R-4.6.1/bin:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export R_MAKEVARS_USER="C:/Users/adf44/Documents/.R/Makevars.win"
export FRMTMB_STAN_CACHE="C:/Users/adf44/source/r/frmtmb-wt-ordbeta/dev/stan-cache"
export TMP="${TMP:-C:/Users/adf44/AppData/Local/Temp}"
export TEMP="$TMP"
cd /c/Users/adf44/source/r/frmtmb-wt-ordbeta
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$script" "$@" > "$log" 2>&1
echo "EXIT $?" >> "$log"
