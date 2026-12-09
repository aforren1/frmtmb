#!/bin/bash
# Reviewer (d089 dcond): hand checks of harm fits, one R process at a time.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_PARALLEL_PORT=11875
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
run() { echo "START $(date +%T) $1 $2 $3"; "$RS" dev/dcond-rev-hand.R tests/testthat/$1.R $2 $3 dev/dcond-rev-hand-$1-$3.rds > dev/dcond-rev-hand-$1-$3.log 2>&1; echo "END $(date +%T) rc=$?"; }
run test-optima 1,2 white_start
run test-nl 6 white_start
run test-se-reparam-reml 2,3 white_start
run test-smooths 4 white_start
run test-mixture-starts 5 white_start
run test-smooth-sd-refit 15 jacobi_start
run test-design-offset 32 jacobi_start
run test-se-reparam 9 jacobi_start
run test-se-tier 34 jacobi_start
run test-grad-verdict 19 jacobi_start
echo "FINAL hand $(date +%T)"
