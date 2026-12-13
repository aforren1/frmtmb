#!/usr/bin/env bash
# Lane cert, punch round 1: reinstall core, the touched test files one per
# process, every extension suite in one session each, and the core
# session, all on the final core. At most two R processes at once.
# Log dev/cert-out/driver3.log, last line "DRIVER3 DONE".
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-cert
cd "$WT" || exit 1
LOG=$WT/dev/cert-out/driver3.log
LANE="C:/Users/adf44/source/r/wt-cert-lib;C:/Users/adf44/source/r/rellib-r29"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
: > "$LOG"
say "driver3 pid $$"

sh dev/cert-install.sh > dev/cert-out/install3.log 2>&1
say "install: $(tail -1 dev/cert-out/install3.log)"

: > dev/cert-out/jobs-p1.txt
for f in cert latres mo-coding review-v29 nl-family gp-field gp-names \
         gp-separation gp-white-limit gp-exact-white gp-by gp-multidim \
         se-limit autoscale; do
  echo "frmtmb tests/testthat/test-$f.R" >> dev/cert-out/jobs-p1.txt
done
bash dev/cert-runpar.sh p1 dev/cert-out/jobs-p1.txt 2 >> "$LOG" 2>&1
cat dev/cert-out/p1.log >> "$LOG"

export FRMTMB_RELLIB="$LANE" NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$WT/dev/stan-cache"
mkdir -p dev/cert-out/sessions3
for p in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn \
         frmtmb.ode frmtmb.sample frmtmb.spatial frmtmb.survival frmtmb; do
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 5; done
  d="$WT/tests/testthat"
  [ "$p" != frmtmb ] && d="$WT/extensions/$p/tests/testthat"
  ( "$RS" dev/release/run-session.R "$p" forward "$d" > dev/cert-out/sessions3/$p.txt 2>&1 ) &
done
wait
for p in dev/cert-out/sessions3/*.txt; do
  say "$(basename "$p"): $(grep -a '^SESSION' "$p" | tail -1) lib $(grep -a '^lib' "$p" | head -1 | cut -c1-160) leaks $(grep -ac '^LEAK' "$p") untagged $(grep -a '^LEAK' "$p" | grep -vc 'with load of')"
done
say "DRIVER3 DONE"
