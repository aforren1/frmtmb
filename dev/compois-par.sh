#!/usr/bin/env bash
# Lane compois: dev/release/run-par.sh with the lane's runner
# (dev/compois-run-tests.R, library arm from COMPOIS_ARM) and its output
# under dev/compois-out/. One R process per test file, N at a time
# (default 2, the lane's cap).
#
#   bash dev/compois-par.sh <tier> <job list> [N]
#
# The job list has one "<package> <test file>" line per file. The caller
# sets the tier's environment (NOT_CRAN, FRMTMB_BRMS_FIT_TESTS, ...).
# Output: dev/compois-out/<tier>-files/<package>--<file>.txt per file and
# dev/compois-out/<tier>.log with the RESULT lines, then
# "<TIER> ran X of Y".
set -u
tier="$1"; list="$2"; N="${3:-2}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
RS="${COMPOIS_RS:-/c/Program Files/R/R-4.6.1/bin/Rscript.exe}"
RUN="$ROOT/dev/compois-run-tests.R"
OUT="$ROOT/dev/compois-out/$tier-files"
LOG="$ROOT/dev/compois-out/$tier.log"
[ -f "$RUN" ] || { echo "runner missing: $RUN"; exit 1; }
[ -s "$list" ] || { echo "empty job list: $list"; exit 1; }
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
MK=C:/Users/adf44/Documents/.R/Makevars.win
export R_MAKEVARS_USER="${R_MAKEVARS_USER:-$MK}"
export FRMTMB_STAN_CACHE="${FRMTMB_STAN_CACHE:-$ROOT/dev/stan-cache}"
: "${TMP:?TMP is unset, and R cannot create its temporary directory}"
rm -rf "$OUT"; mkdir -p "$OUT"; rm -f "$LOG"
cd "$ROOT"
while read -r p f; do
  [ -n "$p" ] || continue
  [ -f "$f" ] || { echo "test file missing: $f"; exit 1; }
  while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 1; done
  o="$OUT/$p--$(basename "$f" .R).txt"
  ( "$RS" "$RUN" "$p" "$f" > "$o" 2>&1 ) &
done < "$list"
wait
want=0; ran=0; prev=""
while read -r p f; do
  [ -n "$p" ] || continue
  if [ "$p" != "$prev" ]; then
    [ -n "$prev" ] && echo "== $prev END ==" >> "$LOG"
    echo "== $p $(grep -c "^$p " "$list") files ==" >> "$LOG"
    prev="$p"
  fi
  want=$((want + 1))
  o="$OUT/$p--$(basename "$f" .R).txt"
  hit=$(grep -a "^RESULT" "$o" | tail -1)
  if [ -n "$hit" ]; then
    ran=$((ran + 1)); echo "$hit" >> "$LOG"
  else
    echo "NO RESULT LINE for $f" >> "$LOG"; tail -5 "$o" >> "$LOG"
  fi
done < "$list"
[ -n "$prev" ] && echo "== $prev END ==" >> "$LOG"
up=$(echo "$tier" | tr '[:lower:]' '[:upper:]')
echo "$up ran $ran of $want" >> "$LOG"
echo "$up ran $ran of $want"
