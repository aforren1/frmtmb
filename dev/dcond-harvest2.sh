#!/bin/bash
# Lane dcond, punch round 1: the calibration harvest again with the
# rebuilt instrument (dev/dcond-measure-lib.R, version 2), one R process
# at a time: the test files, then the help pages. Outputs in
# dev/dcond-out/harvest2/ (version 1's stay in dev/dcond-out/harvest/).
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_PARALLEL_PORT=$((12000 + RANDOM % 1000))
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
OUT=dev/dcond-out/harvest2
mkdir -p "$OUT"
n=0; ok=0
run_list() {
  while read -r mode path; do
    [ -z "$mode" ] && continue
    n=$((n + 1))
    out="$OUT/$(basename "$path").rds"
    if [ -f "$out" ]; then ok=$((ok + 1)); echo "SKIP existing $out"; continue; fi
    echo "START $(date +%T) $mode $path"
    timeout 2400 "$RS" "$2" "$mode" "$path" "$out" > "$OUT/$(basename "$path").log" 2>&1
    rc=$?
    [ -f "$out" ] && ok=$((ok + 1))
    echo "END $(date +%T) rc=$rc $path"
  done < "$1"
}
run_list dev/dcond-out/list-test.txt dev/dcond-harvest.R
run_list dev/dcond-out/list-rd.txt dev/dcond-harvest-rd.R
echo "FINAL harvest2 sources=$n with_output=$ok $(date +%T)"
