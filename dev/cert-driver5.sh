#!/usr/bin/env bash
# Lane cert: after the at-maximum clause and the quad-escape test. Core is
# installed. The changed files one per process, then the core session.
# Log dev/cert-out/driver5.log, last line "DRIVER5 DONE".
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-cert
cd "$WT" || exit 1
LOG=$WT/dev/cert-out/driver5.log
LANE="C:/Users/adf44/source/r/wt-cert-lib;C:/Users/adf44/source/r/rellib-r29"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
: > "$LOG"
say "driver5 pid $$"
: > dev/cert-out/jobs-p3.txt
for f in cert quad-escape-record se-conv se-limit cdfs se-reparam; do
  echo "frmtmb tests/testthat/test-$f.R" >> dev/cert-out/jobs-p3.txt
done
bash dev/cert-runpar.sh p3 dev/cert-out/jobs-p3.txt 2 >> "$LOG" 2>&1
cat dev/cert-out/p3.log >> "$LOG"
export FRMTMB_RELLIB="$LANE" NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$WT/dev/stan-cache"
mkdir -p dev/cert-out/sessions5
"$RS" dev/release/run-session.R frmtmb forward "$WT/tests/testthat" \
  > dev/cert-out/sessions5/frmtmb.txt 2>&1
p=dev/cert-out/sessions5/frmtmb.txt
say "core session: $(grep -a '^SESSION' "$p" | tail -1) | $(grep -a '^lib' "$p" | head -1 | cut -c1-140) | leaks $(grep -ac '^LEAK' "$p") untagged $(grep -a '^LEAK' "$p" | grep -vc 'with load of')"
grep -a 'DETAIL FAIL\|DETAIL ERR' "$p" >> "$LOG"
say "DRIVER5 DONE"
