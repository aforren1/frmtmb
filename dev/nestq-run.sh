#!/bin/sh
# Lane nestq: run one R script from the worktree root with Rtools at the
# END of PATH. Usage: sh dev/nestq-run.sh <script.R> <log> [args...]
# The caller sets NESTQ_LIB / NESTQ_SEEDS etc. in the environment.
cd /c/Users/adf44/source/r/frmtmb-wt-nestq || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_STAN_CACHE=/c/Users/adf44/source/r/frmtmb-wt-nestq/dev/stan-cache
s="$1"; log="$2"; shift 2
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$s" "$@" > "$log" 2>&1
echo "exit $?" >> "$log"
