#!/usr/bin/env bash
# Review of lane misc: rerun every test file that fits a smooth and uses
# newdata, on the lane build's final predict.R (edited 23:13, after the
# lane's full per-file run ended at 19:47). Two R processes at a time.
# Usage: bash misc-rv-smoothsuite.sh
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-misc
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
OUT=$ROOT/dev/reviews/misc-rv-out/smooth-files
LOG=$ROOT/dev/reviews/misc-rv-out/smoothsuite.log
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$ROOT/dev/stan-cache
export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
mkdir -p "$OUT"; rm -f "$OUT"/*.txt "$LOG"
cd "$ROOT"
JOBS=$OUT/jobs
: > "$JOBS"
for f in $(grep -lE "\bs\(|t2\(" tests/testthat/test-*.R extensions/*/tests/testthat/test-*.R | xargs grep -l "newdata"); do
  case "$f" in
    extensions/*) p=$(echo "$f" | cut -d/ -f2) ;;
    *) p=frmtmb ;;
  esac
  echo "$p $f" >> "$JOBS"
done
i=0
export R_PARALLEL_PORT
run_one() {
  p="$1"; f="$2"; k="$3"
  R_PARALLEL_PORT=$((11870 + k % 2)) "$RS" dev/misc-run-test.R "$p" "$f" lane > "$OUT/$p--$(basename "$f").txt" 2>&1
}
while read -r p f; do
  i=$((i + 1))
  run_one "$p" "$f" "$i" &
  if [ $((i % 2)) -eq 0 ]; then wait; fi
done < "$JOBS"
wait
for t in "$OUT"/*.txt; do
  r=$(grep -h "^RESULT" "$t" || echo "RESULT $(basename "$t") NONE")
  echo "$r" >> "$LOG"
done
echo "SMOOTHSUITE DONE $(wc -l < "$JOBS") jobs" >> "$LOG"
