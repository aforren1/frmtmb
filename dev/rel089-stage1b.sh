#!/usr/bin/env bash
# Stage 1b of the 0.89.0 consolidation, on rellib-r30: the follow-up
# probes of semantic steps 2, 5 and 8, three R processes at a time.
#   bash dev/rel089-stage1b.sh
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
NEW=C:/Users/adf44/source/r/rellib-r30
OUT=$ROOT/dev/rel089-log/ms
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$ROOT/dev/stan-cache
echo "STAGE1B START $(date +%T)"
a() { "$RS" dev/rel089-ms2b-why.R "$NEW" > "$OUT/ms2b-r30.txt" 2>&1; echo "ms2b exit $? $(date +%T)"; }
b() { "$RS" dev/rel089-ms3b-flatse.R "$NEW" > "$OUT/ms3b-r30.txt" 2>&1; echo "ms3b exit $? $(date +%T)"; }
c() { "$RS" dev/rel089-ms5-nestq.R "$NEW" > "$OUT/ms5-r30.txt" 2>&1; echo "ms5 exit $? $(date +%T)"; }
a & b & c & wait
echo "STAGE1B DONE $(date +%T)"
