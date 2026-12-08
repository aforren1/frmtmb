#!/usr/bin/env bash
# Run test files one per R process, at most two at once.
# Usage: compoisk-runfiles.sh <logdir> <pkg:file> ...
# A file is a path relative to the worktree. COMPOISK_ARM passes through.
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-compoisk
OUT="$1"; shift
mkdir -p "$OUT"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=${FRMTMB_BRMS_FIT_TESTS:-true}
RS="${COMPOISK_RS:-/c/Program Files/R/R-4.6.1/bin/Rscript.exe}"
port=11500
run_one() {
  local spec="$1" p="${1%%:*}" f="${1#*:}"
  local b; b=$(basename "$f" .R)
  R_PARALLEL_PORT=$2 "$RS" "$WT/dev/compoisk-test1.R" "$p" "$WT/$f" > "$OUT/$p-$b.txt" 2>&1
  local line; line=$(grep "^RESULT" "$OUT/$p-$b.txt" || echo "RESULT $p $b.R CRASHED")
  echo "$line" >> "$OUT/summary.txt"
}
running=0
for spec in "$@"; do
  port=$((port + 1))
  run_one "$spec" "$port" &
  running=$((running + 1))
  if [ "$running" -ge 2 ]; then wait -n; running=$((running - 1)); fi
done
wait
echo "RUNFILES DONE $(wc -l < "$OUT/summary.txt") lines"
