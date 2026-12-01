#!/usr/bin/env bash
# Lane cumse, fix round 2: dev/cumse-r2trace.R over the SE test files, the
# base and the lane arm of each file side by side (two R processes).
#   bash dev/cumse-r2trace.sh
cd C:/Users/adf44/source/r/frmtmb-wt-cumse
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
OUT=dev/cumse-out/r2trace
mkdir -p "$OUT"
for f in tests/testthat/test-se-*.R; do
  b=$(basename "$f" .R)
  "$RS" dev/cumse-r2trace.R base "$f" > "$OUT/base-$b.txt" 2>&1 &
  "$RS" dev/cumse-r2trace.R lane "$f" > "$OUT/lane-$b.txt" 2>&1 &
  wait
done
grep -h "^TRACE" "$OUT"/*.txt
