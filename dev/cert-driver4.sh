#!/usr/bin/env bash
# Lane cert, the user's decision D2 (a non-zero code measured at the
# maximum is certified): the [JOIN] sample again on the final build,
# scored and compared draw by draw with the run before D2; it stops there
# if a draw the corpus calls short lost its short warning. Then the
# touched test files one per process, every extension suite in one
# session each, and the core session. Core is already installed (D2
# build). At most two R processes at once. Log dev/cert-out/driver4.log,
# last line "DRIVER4 DONE" or "DRIVER4 STOPPED".
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-cert
cd "$WT" || exit 1
LOG=$WT/dev/cert-out/driver4.log
LANE="C:/Users/adf44/source/r/wt-cert-lib;C:/Users/adf44/source/r/rellib-r29"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
: > "$LOG"
say "driver4 pid $$; frmtmb installed at $(ls -l --time-style=+%F_%T C:/Users/adf44/source/r/wt-cert-lib/frmtmb/R/frmtmb.rdb | awk '{print $6}')"

[ -d dev/cert-out/sample-preD2 ] || mv dev/cert-out/sample dev/cert-out/sample-preD2
rm -rf dev/cert-out/sample
FC_MAX_DRAWS=5 bash dev/cert-corpus/run-all.sh "$LANE" dev/cert-out/sample DEFECT 0 >> "$LOG" 2>&1
FC_MAX_DRAWS=1 bash dev/cert-corpus/run-all.sh "$LANE" dev/cert-out/sample CONTROL 0 >> "$LOG" 2>&1
"$RS" dev/cert-score.R dev/cert-out/sample > dev/cert-out/score2.log 2>&1
"$RS" dev/cert-d2-diff.R dev/cert-out/sample-preD2 dev/cert-out/sample > dev/cert-out/d2-diff.log 2>&1
say "sample: $(grep 'worse than' dev/cert-out/score2.log) / $(grep 'controls warned' dev/cert-out/score2.log) / $(grep 'CERTIFIED-SHORT' dev/cert-out/d2-diff.log)"
cs=$(grep 'CERTIFIED-SHORT' dev/cert-out/d2-diff.log | awk '{print $2}')
wr=$(grep 'worse than' dev/cert-out/score2.log | awk '{print $NF}')
if [ "${cs:-x}" != "0" ] || [ "${wr:-x}" != "0" ]; then
  say "DRIVER4 STOPPED: a short draw lost its warning or a draw is worse"
  exit 0
fi

: > dev/cert-out/jobs-p2.txt
for f in cert latres mo-coding review-v29 nl-family gp-field gp-names \
         gp-separation gp-white-limit gp-exact-white gp-by gp-multidim \
         se-limit autoscale se-conv se-reparam cdfs design-offset \
         fit-restart ranef-centered slope-center nonfinite-gradient; do
  echo "frmtmb tests/testthat/test-$f.R" >> dev/cert-out/jobs-p2.txt
done
bash dev/cert-runpar.sh p2 dev/cert-out/jobs-p2.txt 2 >> "$LOG" 2>&1
cat dev/cert-out/p2.log >> "$LOG"

export FRMTMB_RELLIB="$LANE" NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$WT/dev/stan-cache"
rm -rf dev/cert-out/sessions4; mkdir -p dev/cert-out/sessions4
for p in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn \
         frmtmb.ode frmtmb.sample frmtmb.spatial frmtmb.survival frmtmb; do
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 5; done
  d="$WT/tests/testthat"
  [ "$p" != frmtmb ] && d="$WT/extensions/$p/tests/testthat"
  ( "$RS" dev/release/run-session.R "$p" forward "$d" > dev/cert-out/sessions4/$p.txt 2>&1 ) &
done
wait
for p in dev/cert-out/sessions4/*.txt; do
  say "$(basename "$p"): $(grep -a '^SESSION' "$p" | tail -1) | $(grep -a '^lib' "$p" | head -1 | cut -c1-140) | leaks $(grep -ac '^LEAK' "$p") untagged $(grep -a '^LEAK' "$p" | grep -vc 'with load of')"
done
say "DRIVER4 DONE"
