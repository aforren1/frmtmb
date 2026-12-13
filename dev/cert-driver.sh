#!/usr/bin/env bash
# Lane cert's long runs, one after another, at most two R processes at
# once. Run from anywhere; log: dev/cert-out/driver.log, last line
# "DRIVER DONE".
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-cert
cd "$WT" || exit 1
LOG=$WT/dev/cert-out/driver.log
LANE="C:/Users/adf44/source/r/wt-cert-lib;C:/Users/adf44/source/r/rellib-r29"
BASE="C:/Users/adf44/source/r/rellib-r29"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
mkdir -p dev/cert-out
: > "$LOG"
say "driver pid $$"

# 1. the precedence defects on both builds
"$RS" dev/cert-prec.R "$BASE" base > dev/cert-out/prec-base.log 2>&1 &
"$RS" dev/cert-prec.R "$LANE" lane > dev/cert-out/prec-lane.log 2>&1 &
wait
say "prec done: $(tail -1 dev/cert-out/prec-base.log) / $(tail -1 dev/cert-out/prec-lane.log)"

# 2. the [JOIN] sample on the lane build (0.88.0's arm is the baseline)
rm -rf dev/cert-out/sample
FC_MAX_DRAWS=5 bash dev/cert-corpus/run-all.sh "$LANE" dev/cert-out/sample DEFECT 0 >> "$LOG" 2>&1
FC_MAX_DRAWS=1 bash dev/cert-corpus/run-all.sh "$LANE" dev/cert-out/sample CONTROL 0 >> "$LOG" 2>&1
"$RS" dev/cert-score.R dev/cert-out/sample > dev/cert-out/score.log 2>&1
say "sample done: $(tail -1 dev/cert-out/score.log)"

# 3. frm() time on the 151 controls, one process at a time, the two
#    builds back to back in alternating order
rm -f dev/cert-out/timing.tsv
i=0
for id in $(ls dev/cert-corpus/cases | grep '^c-' | sed 's/[.]R$//'); do
  i=$((i + 1))
  if [ $((i % 2)) -eq 0 ]; then order="$BASE $LANE"; else order="$LANE $BASE"; fi
  for L in $order; do
    "$RS" dev/cert-timing.R "$L" "$id" dev/cert-out/timing.tsv >> dev/cert-out/timing.log 2>&1
  done
done
say "timing done: $(grep -c TIMING dev/cert-out/timing.log) runs"

# 4. every suite, one file per process, two at a time
: > dev/cert-out/jobs-all.txt
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> dev/cert-out/jobs-all.txt; done
for e in extensions/*/; do
  p=$(basename "$e")
  for f in "$e"tests/testthat/test-*.R; do
    [ -f "$f" ] && echo "$p $f" >> dev/cert-out/jobs-all.txt
  done
done
bash dev/cert-runpar.sh all dev/cert-out/jobs-all.txt 2 >> "$LOG" 2>&1
say "suites done: $(grep -c '^RESULT' dev/cert-out/all.log) RESULT lines"

# 5. one session per suite, alphabetical order, two at a time
export FRMTMB_RELLIB="$LANE" NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$WT/dev/stan-cache"
mkdir -p dev/cert-out/sessions
for p in frmtmb frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn \
         frmtmb.ode frmtmb.sample frmtmb.spatial frmtmb.survival; do
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 5; done
  d="$WT/tests/testthat"
  [ "$p" != frmtmb ] && d="$WT/extensions/$p/tests/testthat"
  ( "$RS" dev/release/run-session.R "$p" forward "$d" > dev/cert-out/sessions/$p.txt 2>&1 ) &
done
wait
for p in dev/cert-out/sessions/*.txt; do
  say "$(basename "$p"): $(grep -a '^SESSION' "$p" | tail -1) leaks $(grep -ac '^LEAK' "$p")"
done
say "DRIVER DONE"
