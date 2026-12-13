#!/usr/bin/env bash
# Stage 1 of the 0.89.0 consolidation, on the merged build in rellib-r30:
# the semantic-step probes, then a focus tier of the files the merge and
# the consolidation edits reach (built from the tree's directories now),
# then the new and changed tests on rellib-r29 and on lane sedrop's
# library. At most three R processes at a time.
#   bash dev/rel089-stage1.sh
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R=C:/Users/adf44/source/r
NEW=$R/rellib-r30
OUT=$ROOT/dev/rel089-log/ms
mkdir -p "$OUT"
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$ROOT/dev/stan-cache
echo "STAGE1 START $(date +%T)"
a() { "$RS" dev/rel089-ms2-sepheld.R "$NEW" > "$OUT/ms2-r30.txt" 2>&1; echo "ms2 r30 exit $? $(date +%T)"; }
b() { "$RS" dev/rel089-ms3-flat.R "$NEW" > "$OUT/ms3-r30.txt" 2>&1; echo "ms3 r30 exit $? $(date +%T)"; }
c() { "$RS" dev/rel089-ms4-hmmdoc.R "$NEW" > "$OUT/ms4-r30.txt" 2>&1; echo "ms4 r30 exit $? $(date +%T)"; }
a & b & c & wait
# the focus tier: every file the merge or the consolidation edits reach
{
  for f in tests/testthat/test-cert*.R tests/testthat/test-se-*.R \
           tests/testthat/test-separation-prior.R tests/testthat/test-gp-*.R \
           tests/testthat/test-families-extreme.R \
           tests/testthat/test-family-fitend.R \
           tests/testthat/test-fit-restart.R \
           tests/testthat/test-quadrature-nested.R \
           tests/testthat/test-quad-escape-record.R \
           tests/testthat/test-diagnostics-ux.R \
           tests/testthat/test-conditions-census.R \
           tests/testthat/test-codemeta.R; do
    [ -f "$f" ] && echo "frmtmb $ROOT/$f"
  done
  for f in extensions/frmtmb.latent/tests/testthat/test-hmm*.R; do
    echo "frmtmb.latent $ROOT/$f"
  done
} | sort -u -k2 > "$OUT/focus1-jobs.txt"
echo "focus1 jobs $(wc -l < "$OUT/focus1-jobs.txt")"
bash dev/release/run-par.sh rel089-focus1 "$OUT/focus1-jobs.txt" 3
echo "focus1 done $(date +%T)"
# the new and changed tests seen failing on the base build and on the
# lane builds each was written on
d() { FRMTMB_RELLIB=$R/rellib-r29 "$RS" dev/release/run-tests.R frmtmb "$ROOT/tests/testthat/test-separation-prior.R" > "$OUT/r29-separation-prior.txt" 2>&1; echo "r29 sep exit $? $(date +%T)"; }
e() { FRMTMB_RELLIB="$R/wt-sedrop-lib;$R/rellib-r29" "$RS" dev/release/run-tests.R frmtmb "$ROOT/tests/testthat/test-separation-prior.R" > "$OUT/sedrop-separation-prior.txt" 2>&1; echo "sedrop sep exit $? $(date +%T)"; }
f() { "$RS" dev/rel089-ms2-sepheld.R "$R/wt-sedrop-lib;$R/rellib-r29" > "$OUT/ms2-sedrop.txt" 2>&1; echo "ms2 sedrop exit $? $(date +%T)"; }
d & e & f & wait
echo "STAGE1 DONE $(date +%T)"
