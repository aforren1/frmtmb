#!/bin/bash
# Reviewer re-check 1 (d089 dcond): v2 harm-class hand checks, one R process at a time.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_PARALLEL_PORT=11881
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
run() { echo "START $(date +%T) $1 $2 $3"; "$RS" dev/dcond-rev-hand2.R tests/testthat/$1.R $2 $3 dev/dcond-rev-hand2-$1.rds > dev/dcond-rev-hand2-$1.log 2>&1; echo "END $(date +%T) rc=$?"; }
run test-optima 2 white_start
run test-mixture-starts 34 white_start
run test-design-offset 22 white_start
run test-nl 14 white_start
run test-smooth-sd-refit 2 jacobi_start
run test-autoscale 19 jacobi_start,white_start
run test-slope-center 17 jacobi_start
echo "FINAL hand2 $(date +%T)"
