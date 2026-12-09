#!/bin/bash
# Reviewer re-check 2: rebuild check on two more "step (spread)" rows.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_PARALLEL_PORT=11885
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
run() { echo "START $(date +%T) $1"; "$RS" dev/dcond-rev-hand2.R tests/testthat/$1.R $2 $3 dev/dcond-rev-hand3-$1.rds > dev/dcond-rev-hand3-$1.log 2>&1; echo "END $(date +%T) rc=$?"; }
run test-se-check 8 white_start
run test-quadrature-nested 17 white_start
echo "FINAL hand3 $(date +%T)"
