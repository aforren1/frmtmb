#!/bin/bash
# Lane dcond: run dev/dcond-harvest-rd.R over a list of sources, one R
# process at a time. Usage: bash dev/dcond-harvest.sh <list> <tag>
# Each list line: "<mode> <path>". An existing output is not rerun.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_PARALLEL_PORT=$((11000 + RANDOM % 1000))
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
n=0; ok=0
while read -r mode path; do
  [ -z "$mode" ] && continue
  n=$((n + 1))
  out="dev/dcond-out/harvest/$(basename "$path").rds"
  if [ -f "$out" ]; then ok=$((ok + 1)); echo "SKIP existing $out"; continue; fi
  echo "START $(date +%T) $mode $path"
  timeout 1500 "$RS" dev/dcond-harvest-rd.R "$mode" "$path" "$out" \
    > "dev/dcond-out/harvest/$(basename "$path").log" 2>&1
  rc=$?
  [ -f "$out" ] && ok=$((ok + 1))
  echo "END $(date +%T) rc=$rc $path"
done < "$1"
echo "FINAL $2 sources=$n with_output=$ok $(date +%T)"
