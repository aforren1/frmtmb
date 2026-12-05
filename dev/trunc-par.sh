#!/usr/bin/env bash
# Lane trunc: run a job list ("<package> <test file>" per line), one R
# process per file, N at a time, through dev/trunc-runtest.R, and write
# the RESULT lines in list order to dev/trunc-out/<tier>.log, then
# "<TIER> ran X of Y". RS may name another Rscript (the OpenBLAS copy).
#   bash dev/trunc-par.sh <tier> <job list> [N]
set -u
tier="$1"; list="$2"; N="${3:-2}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
RS="${RS:-/c/Program Files/R/R-4.6.1/bin/Rscript.exe}"
RUN="$ROOT/dev/trunc-runtest.R"
OUT="$ROOT/dev/trunc-out/$tier-files"
LOG="$ROOT/dev/trunc-out/$tier.log"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
: "${TMP:?TMP is unset}"
rm -rf "$OUT"; mkdir -p "$OUT"; rm -f "$LOG"
while read -r p f; do
  [ -n "$p" ] || continue
  while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 1; done
  ( "$RS" "$RUN" "$p" "$f" > "$OUT/$p--$(basename "$f" .R).txt" 2>&1 ) &
done < "$list"
wait
want=0; ran=0
{
  while read -r p f; do
    [ -n "$p" ] || continue
    want=$((want + 1))
    o="$OUT/$p--$(basename "$f" .R).txt"
    hit=$(grep -a "^RESULT" "$o" | tail -1)
    if [ -n "$hit" ]; then
      ran=$((ran + 1)); echo "$p $hit"
      grep -a "^\[FAIL\]\|^\[ERR\]\|^\[WARN\]" "$o" | cut -c1-300
    else
      echo "$p NO RESULT LINE for $f"; tail -5 "$o"
    fi
  done < "$list"
  echo "$(echo "$tier" | tr a-z A-Z) ran $ran of $want"
} > "$LOG"
