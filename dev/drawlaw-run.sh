#!/usr/bin/env bash
# Lane drawlaw: run one R script, alone, with its output in a log.
#   bash dev/drawlaw-run.sh <log> <script.R> [args...]
# Rtools goes at the END of PATH (first on PATH, Rscript segfaults under
# Git Bash); one Rscript per call, as lane-env-r086.md asks.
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
: "${TMP:?TMP is unset}"
mkdir -p "$(dirname "$log")"
"$RS" "$@" > "$log" 2>&1
echo "EXIT $?" >> "$log"
