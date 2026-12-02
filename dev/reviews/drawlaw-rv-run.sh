#!/usr/bin/env bash
# Review of lane drawlaw: run one R script alone, Rtools at the END of
# PATH, output to a log.  bash drawlaw-rv-run.sh <log> <script.R> [args]
set -u
log="$1"; shift
ROOT=C:/Users/adf44/source/r/frmtmb-wt-drawlaw
cd "$ROOT" || exit 1
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export NOT_CRAN=true
mkdir -p "$(dirname "$log")"
"$RS" "$@" > "$log" 2>&1
echo "EXIT $?" >> "$log"
