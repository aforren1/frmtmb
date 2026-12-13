#!/bin/bash
# Lane dcond, punch round 2: the full scan on the drawn quick-path
# directions (dev/dcond-quickcheck.R check), one R process at a time.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
while read -r src idx; do
  [ -z "$src" ] && continue
  echo "START $(date +%T) $src $idx"
  timeout 1800 "$RS" dev/dcond-quickcheck.R check "tests/testthat/$src.R" "$idx" \
    "dev/dcond-out/quick-$src.tsv" > "dev/dcond-out/quick-$src.log" 2>&1
  echo "END $(date +%T) rc=$? $src"
done < dev/dcond-out/quick-sample.txt
echo "FINAL quickcheck $(date +%T)"
