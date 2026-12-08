#!/usr/bin/env bash
# Stage 1 of the 0.88.0 consolidation, after the focus tier
# (dev/rel088-log/focus1.sh, msys PID given as $1): the merge-step probes
# on the nine-lane build, two R processes at a time.
#   bash dev/rel088-stage1.sh <focus1 pid>
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel088
. "$ROOT/dev/rel088-env.sh"
cd "$ROOT"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
LIB=C:/Users/adf44/source/r/rellib-r28
OUT=$ROOT/dev/rel088-log/ms
mkdir -p "$OUT" dev/rel088-kt/out
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$ROOT/dev/stan-cache
while kill -0 "$1" 2>/dev/null; do sleep 20; done
echo "focus1 ended $(date +%T)"
a() { "$RS" dev/rel088-kt/silent3-silent3-alias-perturb.R > dev/rel088-kt/out/silent3-alias-perturb.txt 2>&1; echo "alias sweep exit $? $(date +%T)"; }
b() { "$RS" dev/rel088-ms4-nlslope.R "$LIB" 1:3 > "$OUT/ms4-nlslope.txt" 2>&1; echo "ms4 exit $? $(date +%T)"; }
c() { "$RS" dev/rel088-ms6-cptrunc.R "$LIB" > "$OUT/ms6-cptrunc.txt" 2>&1; echo "ms6 exit $? $(date +%T)"; }
d() { "$RS" dev/rel088-kt/parity4-parity4-rv-gp.R > dev/rel088-kt/out/parity4-rv-gp.txt 2>&1; echo "rv-gp exit $? $(date +%T)"; }
e() { FRMTMB_RELLIB=C:/Users/adf44/source/r/rellib-r27 "$RS" dev/release/run-tests.R frmtmb "$ROOT/tests/testthat/test-se-lost-re-predict.R" > "$OUT/r27-se-lost-re-predict.txt" 2>&1; echo "r27 test exit $? $(date +%T)"; }
a & b & wait
c & d & wait
e
echo "STAGE1 DONE $(date +%T)"
