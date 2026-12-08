#!/usr/bin/env bash
# Stage 2a of the 0.88.0 consolidation, on the ten-lane build: merge step
# 2's probe, main's check a (the ar-limit fixtures against (1 | g)) and
# check b (the nine test files whose fits the re-measure changed, new
# against rellib-r27), three R processes at a time.
#   bash dev/rel088-stage2a.sh
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel088
. "$ROOT/dev/rel088-env.sh"
cd "$ROOT"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R=C:/Users/adf44/source/r
NEW=$R/rellib-r28
OLD=$R/rellib-r27
OUT=$ROOT/dev/rel088-log/s2a
mkdir -p "$OUT/chkb" dev/rel088-kt/out
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$ROOT/dev/stan-cache
jobs_list() {
  echo "ms2 $RS dev/rel088-ms2-heldcenter.R $NEW 1:3"
  echo "rv2new $RS dev/rel088-kt/seremeas-seremeas-rv-2.R lane"
  echo "rv2old $RS dev/rel088-kt/seremeas-seremeas-rv-2.R base"
  for pf in "frmtmb tests/testthat/test-gp-start.R" \
            "frmtmb tests/testthat/test-ce-bands.R" \
            "frmtmb tests/testthat/test-optrap.R" \
            "frmtmb tests/testthat/test-se-limit.R" \
            "frmtmb tests/testthat/test-importance.R" \
            "frmtmb tests/testthat/test-gp-noncentered.R" \
            "frmtmb tests/testthat/test-brms-names-specials.R" \
            "frmtmb.learn extensions/frmtmb.learn/tests/testthat/test-stan-identity.R" \
            "frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-flat-prior.R"; do
    set -- $pf
    b=$(basename "$2" .R)
    echo "chkb-$b-new $RS dev/rel088-chkb-run.R $NEW $1 $ROOT/$2 $OUT/chkb/$b-new.rds"
    echo "chkb-$b-old $RS dev/rel088-chkb-run.R $OLD $1 $ROOT/$2 $OUT/chkb/$b-old.rds"
  done
}
jobs_list > "$OUT/jobs.txt"
while read -r name rs rest; do
  while [ "$(jobs -rp | wc -l)" -ge 3 ]; do sleep 2; done
  ( "$RS" $rest > "$OUT/$name.txt" 2>&1; echo "$name exit $? $(date +%T)" ) &
done < <(sed 's|^\([^ ]*\) /c/Program Files/R/R-4.6.1/bin/Rscript.exe |\1 RS |' "$OUT/jobs.txt")
wait
"$RS" dev/rel088-chkb-compare.R "$OUT/chkb" > "$OUT/chkb-compare.txt" 2>&1
echo "compare exit $?"
echo "STAGE2A DONE $(date +%T)"
