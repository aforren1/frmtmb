#!/bin/bash
# Lane dcond, phase 1b punch round 1: dev/dcond-join.R in its draw and
# mode forms (pkg over draws 0 to 4 of the 7 ulp-unstable defect cases;
# the autoscale and optimizer-basis ablations), at most two R processes.
# The last line, "FINAL join-extra ...", is written by this script.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export OUT=dev/dcond-out/join-extra
mkdir -p "$OUT"
one() {
  set -- $1
  echo "START $(date +%T) $1 $2 $3"
  timeout 1800 "$RS" dev/dcond-join.R "$1" "$OUT" "$2" "$3" > "$OUT/$1_k$2_$3.log" 2>&1
  echo "END $(date +%T) rc=$? $1 $2 $3"
}
export -f one
xargs -P 2 -I{} bash -c 'one "{}"' < dev/dcond-out/join-extra-jobs.txt
echo "FINAL join-extra jobs=$(wc -l < dev/dcond-out/join-extra-jobs.txt) with_output=$(ls $OUT/*.tsv 2>/dev/null | wc -l) $(date +%T)"
