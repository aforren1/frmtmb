#!/usr/bin/env bash
# Stage 1b of the 0.88.0 consolidation: merge step 6's probe again (row
# densities), and merge step 4's probe on each arm that holds one of the
# two lanes alone (base 0.87.1, nlpole2's build, slopes2's build), two R
# processes at a time.
#   bash dev/rel088-stage1b.sh
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel088
. "$ROOT/dev/rel088-env.sh"
cd "$ROOT"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R=C:/Users/adf44/source/r
OUT=$ROOT/dev/rel088-log/ms
export NOT_CRAN=true
a() { "$RS" dev/rel088-ms6-cptrunc.R "$R/rellib-r28" > "$OUT/ms6-cptrunc.txt" 2>&1; echo "ms6 exit $? $(date +%T)"; }
b() { "$RS" dev/rel088-ms4-nlslope.R "$R/rellib-r27" 1:3 > "$OUT/ms4-nlslope-r27.txt" 2>&1; echo "ms4 r27 exit $? $(date +%T)"; }
c() { "$RS" dev/rel088-ms4-nlslope.R "$R/wt-nlpole2-lib;$R/rellib-r27" 1:3 > "$OUT/ms4-nlslope-nlpole2.txt" 2>&1; echo "ms4 nlpole2 exit $? $(date +%T)"; }
d() { "$RS" dev/rel088-ms4-nlslope.R "$R/wt-slopes2-lib;$R/rellib-r27" 1:3 > "$OUT/ms4-nlslope-slopes2.txt" 2>&1; echo "ms4 slopes2 exit $? $(date +%T)"; }
a & b & wait
c & d & wait
echo "STAGE1B DONE $(date +%T)"
