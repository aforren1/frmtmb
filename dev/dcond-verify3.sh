#!/bin/bash
# Lane dcond, punch round 1: the harm checks of the third run again, now
# with the curvature at the package rule's own step (c_pkg), then the
# harm classes. One R process at a time.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
for src in $(sed 's/#.*//' dev/dcond-out/harm-ids.txt | sort -u); do
  idx=$(grep "^$src#" dev/dcond-out/harm-ids.txt | sed 's/.*#//' | sort -n | paste -sd, -)
  echo "START $(date +%T) $src $idx"
  timeout 2400 "$RS" dev/dcond-verify.R "tests/testthat/$src.R" "$idx" \
    natural,units,optimizer,design,jacobi_opt,jacobi_start,white_start \
    "dev/dcond-out/verify-$src.tsv" > "dev/dcond-out/verify-$src.log" 2>&1
  echo "END $(date +%T) rc=$? $src"
done
"$RS" dev/dcond-harm.R > dev/dcond-out/harm.txt 2>&1
echo "harm rc=$? $(date +%T)"
echo "FINAL verify3 $(date +%T)"
