#!/usr/bin/env bash
# Lane cox: run one R script (test runner or probe) with the round's
# environment; the output goes to dev/cox-out/<tag>.txt.
#   bash dev/cox-rt.sh <tag> <script> [args...]
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-cox
tag="$1"; shift
mkdir -p "$ROOT/dev/cox-out"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS="${FRMTMB_BRMS_FIT_TESTS:-true}"
: "${TMP:?TMP is unset}"
cd "$ROOT"
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$@" > "dev/cox-out/$tag.txt" 2>&1
echo "exit=$? $tag"
