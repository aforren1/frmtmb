#!/usr/bin/env bash
# Lane ordmix: dev/release/run-par.sh with its output in the lane's own
# log directory. One R process per test file, N at a time (2 on the
# shared machine), through dev/release/run-tests.R.
#   bash dev/ordmix-r86-par.sh <tier> <job list> [N] [arm]
#     arm: lane (FRMTMB_RELLIB = the lane library first; default) | base
set -u
tier="$1"; list="$2"; N="${3:-2}"; arm="${4:-lane}"
ROOT=/c/Users/adf44/source/r/frmtmb-wt-ordmix
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RUN="$ROOT/dev/release/run-tests.R"
OUT="$ROOT/dev/ordmix-r86-out/$tier-files"
LOG="$ROOT/dev/ordmix-r86-out/$tier.log"
[ -s "$list" ] || { echo "empty job list: $list"; exit 1; }
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export NOT_CRAN=true
if [ "$arm" = "lane" ]; then
  export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-ordmix-lib
else
  unset FRMTMB_RELLIB
fi
: "${TMP:?TMP is unset, and R cannot create its temporary directory}"
cd "$ROOT" || exit 1
rm -rf "$OUT"; mkdir -p "$OUT"; rm -f "$LOG"
port=21860
while read -r p f; do
  [ -n "$p" ] || continue
  [ -f "$f" ] || { echo "test file missing: $f"; exit 1; }
  while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 1; done
  port=$((port + 1))
  o="$OUT/$p--$(basename "$f" .R).txt"
  ( R_PARALLEL_PORT=$port "$RS" "$RUN" "$p" "$f" > "$o" 2>&1 ) &
done < "$list"
wait
want=0; ran=0
while read -r p f; do
  [ -n "$p" ] || continue
  want=$((want + 1))
  o="$OUT/$p--$(basename "$f" .R).txt"
  hit=$(grep -a "^RESULT" "$o" | tail -1)
  if [ -n "$hit" ]; then
    ran=$((ran + 1)); echo "$p $hit" >> "$LOG"
  else
    echo "NO RESULT LINE for $p $f" >> "$LOG"; tail -5 "$o" >> "$LOG"
  fi
done < "$list"
echo "$tier ran $ran of $want" >> "$LOG"
echo "$tier ran $ran of $want"
