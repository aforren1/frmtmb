#!/usr/bin/env bash
# Lane parity3: run a list of test files, one R process per file, N at a
# time (default 1), through dev/release/run-tests.R with the lane's library
# ahead of rellib-r23 (FRMTMB_RELLIB). One log per file under
# dev/parity3-tests/<tier>/ and the RESULT lines in <tier>.log there.
#   bash dev/parity3-runpar.sh <tier> <job list> [N]
# The job list has one "<package> <test file>" line per file. The caller
# sets NOT_CRAN, FRMTMB_BRMS_FIT_TESTS. PARITY3_BASE=1 runs the base build
# alone (no lane library), for a "before" arm.
set -u
tier="$1"; list="$2"; N="${3:-1}"
ROOT=C:/Users/adf44/source/r/frmtmb-wt-parity3
RS="${PARITY3_RS:-/c/Program Files/R/R-4.6.1/bin/Rscript.exe}"
RUN="$ROOT/dev/release/run-tests.R"
OUT="$ROOT/dev/parity3-tests/$tier"
LOG="$OUT.log"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
if [ "${PARITY3_BASE:-}" = "1" ]; then
  export FRMTMB_RELLIB=""
else
  export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-parity3-lib
fi
: "${TMP:?TMP is unset}"
rm -rf "$OUT"; mkdir -p "$OUT"; rm -f "$LOG"
i=0
while read -r p f; do
  [ -n "$p" ] || continue
  [ -f "$f" ] || { echo "test file missing: $f"; exit 1; }
  while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 1; done
  i=$((i + 1))
  o="$OUT/$p--$(basename "$f" .R).txt"
  ( cd "$(dirname "$f")" && R_PARALLEL_PORT=$((11500 + i % 50)) \
      "$RS" "$RUN" "$p" "$f" > "$o" 2>&1; echo "EXIT $? $RS $RUN $p $f" >> "$o" ) &
done < "$list"
wait
grep -h "^RESULT\|^lib:" "$OUT"/*.txt > "$LOG"
echo "$tier ran $(grep -c '^RESULT' "$LOG") of $(grep -c . "$list")" >> "$LOG"
