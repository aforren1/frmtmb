#!/bin/bash
# Lane dcond, punch round 1: the harm checks again for the test files
# whose jacobi_start system was the same matrix as jacobi_opt (the fit
# was started at its optimum, so dcond_measure() keeps one copy), with
# jacobi_opt among the systems checked.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
for src in test-autoscale test-gp-start test-ranef-centered test-se-check test-slope-center; do
  idx=$(grep "^$src#" dev/dcond-out/harm-ids.txt | sed 's/.*#//' | sort -n | paste -sd, -)
  echo "START $(date +%T) $src $idx"
  timeout 2400 "$RS" dev/dcond-verify.R "tests/testthat/$src.R" "$idx" \
    units,optimizer,jacobi_opt,jacobi_start,white_start \
    "dev/dcond-out/verify-$src.tsv" > "dev/dcond-out/verify-$src.log" 2>&1
  echo "END $(date +%T) rc=$? $src"
done
echo "FINAL verify2 $(date +%T)"
