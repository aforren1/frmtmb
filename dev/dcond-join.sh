#!/bin/bash
# Lane dcond, phase 1b: dev/dcond-join.R over every corpus case, one R
# process per case, at most two at a time. Outputs in dev/dcond-out/join/.
# The last line, "FINAL join ...", is written by this script.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
OUT=dev/dcond-out/join
mkdir -p "$OUT"
one() {
  id="$1"
  [ -f "$OUT/$id.tsv" ] && { echo "SKIP $id"; return; }
  echo "START $(date +%T) $id"
  timeout 2400 "$RS" dev/dcond-join.R "$id" "$OUT" > "$OUT/$id.log" 2>&1
  echo "END $(date +%T) rc=$? $id"
}
export -f one
export OUT RS
xargs -P 2 -I{} bash -c 'one {}' < dev/dcond-out/join-ids.txt
echo "FINAL join cases=$(wc -l < dev/dcond-out/join-ids.txt) with_output=$(ls $OUT/*.tsv 2>/dev/null | wc -l) $(date +%T)"
