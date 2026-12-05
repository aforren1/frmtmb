#!/usr/bin/env bash
# Lane ordinal, round of 2026-12-03: dev/release/run-par.sh for this
# lane's libraries. Runs a job list of "<package> <test file>" lines,
# one R process per file, N at a time, through dev/ordinal-r87-runtest.R
# (lane library, uplib-r87 with brms 2.24.0, rellib-r25, user library).
#
#   bash dev/ordinal-r87-par.sh <tier> <job list> <N> <arm> [Rscript]
#
# The caller sets the tier's environment (NOT_CRAN is set by the
# runner; FRMTMB_BRMS_FIT_TESTS by the caller). Output:
# dev/ordinal-r87-out/<tier>-files/<package>--<file>.txt per file and
# dev/ordinal-r87-out/<tier>.log with every RESULT line and the
# failure, error and skip lines, then "<TIER> ran X of Y".
set -u
tier="$1"; list="$2"; N="$3"; arm="$4"
RS="${5:-/c/Program Files/R/R-4.6.1/bin/Rscript.exe}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
RUN="$ROOT/dev/ordinal-r87-runtest.R"
OUT="$ROOT/dev/ordinal-r87-out/$tier-files"
LOG="$ROOT/dev/ordinal-r87-out/$tier.log"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
: "${TMP:?TMP is unset, and R cannot create its temporary directory}"
rm -rf "$OUT"; mkdir -p "$OUT"; rm -f "$LOG"
cd "$ROOT"
while read -r p f; do
  [ -n "$p" ] || continue
  [ -f "$f" ] || { echo "test file missing: $f"; exit 1; }
  while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 1; done
  o="$OUT/$p--$(basename "$f" .R).txt"
  ( "$RS" "$RUN" "$arm" "$p" "$f" > "$o" 2>&1 ) &
done < "$list"
wait
want=0; ran=0
up=$(echo "$tier" | tr '[:lower:]' '[:upper:]')
{
  while read -r p f; do
    [ -n "$p" ] || continue
    want=$((want + 1))
    o="$OUT/$p--$(basename "$f" .R).txt"
    hit=$(grep -a "^RESULT" "$o" | tail -1)
    if [ -n "$hit" ]; then
      ran=$((ran + 1)); echo "$p $hit"
      grep -a -E "^\[(failure|error|warning)\]" "$o"
    else
      echo "NO RESULT LINE for $p $f"; tail -5 "$o"
    fi
  done < "$list"
  echo "$up ran $ran of $want"
} > "$LOG"
tail -1 "$LOG"
