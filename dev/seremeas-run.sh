#!/usr/bin/env bash
# Run one R script of lane seremeas with the toolchain on PATH.
#   bash dev/seremeas-run.sh <script.R> [args...]
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-seremeas/dev/stan-cache
export R_PARALLEL_PORT=${R_PARALLEL_PORT:-11881}
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$@"
