#!/bin/bash
# Lane dcond, punch round 1: the version 2 harvest (dev/dcond-harvest2.sh),
# then its summary, then every harm fit checked against the AD Hessian or
# the objective (dev/dcond-verify.R, with every system a candidate can be
# a copy of), then the harm classes (dev/dcond-harm.R); one R process at
# a time.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
bash dev/dcond-harvest2.sh > dev/dcond-out/harvest2.driverlog 2>&1
echo "harvest ended $(date +%T): $(tail -1 dev/dcond-out/harvest2.driverlog)"
"$RS" dev/dcond-summarize.R > dev/dcond-out/summary.txt 2>&1
echo "summary rc=$? $(date +%T)"
grep '^harm:' dev/dcond-out/summary.txt | sed 's/.*(//; s/).*//' | tr ',' '\n' | sed 's/^ *//' | grep '#' | sort -u > dev/dcond-out/harm-ids.txt
echo "harm fits $(wc -l < dev/dcond-out/harm-ids.txt)"
for src in $(sed 's/#.*//' dev/dcond-out/harm-ids.txt | sort -u); do
  idx=$(grep "^$src#" dev/dcond-out/harm-ids.txt | sed 's/.*#//' | sort -n | paste -sd, -)
  f="tests/testthat/$src.R"
  if [ ! -f "$f" ]; then echo "SKIP $src $idx (not a test file)"; continue; fi
  echo "START $(date +%T) $src $idx"
  timeout 2400 "$RS" dev/dcond-verify.R "$f" "$idx" \
    natural,units,optimizer,design,jacobi_opt,jacobi_start,white_start \
    "dev/dcond-out/verify-$src.tsv" > "dev/dcond-out/verify-$src.log" 2>&1
  echo "END $(date +%T) rc=$? $src"
done
"$RS" dev/dcond-harm.R > dev/dcond-out/harm.txt 2>&1
echo "harm rc=$? $(date +%T)"
echo "FINAL punch1 $(date +%T)"
