#!/usr/bin/env bash
# Review of lane drawlaw: two slots, one R process each, one after another.
set -u
ROOT=C:/Users/adf44/source/r/frmtmb-wt-drawlaw
cd "$ROOT" || exit 1
R=dev/reviews/drawlaw-rv-run.sh
O=dev/reviews/drawlaw-rv-out
LIB=C:/Users/adf44/source/r/wt-drawlaw-lib
slotA() {
  bash $R $O/cov-S0.1.txt dev/reviews/drawlaw-rv-cov.R $LIB S0.1 1 200
  bash $R $O/cov-S0.2.txt dev/reviews/drawlaw-rv-cov.R $LIB S0.2 1 200
  bash $R $O/cov-pslope.txt dev/reviews/drawlaw-rv-cov.R $LIB pslope 1 100
  bash $R $O/cov-bslope.txt dev/reviews/drawlaw-rv-cov.R $LIB bslope 1 100
  bash $R $O/cov-slpw.txt dev/reviews/drawlaw-rv-cov.R $LIB slpw 21 60
}
slotB() {
  bash $R $O/route-lane.txt dev/reviews/drawlaw-rv-route.R $LIB lane
  bash $R $O/route-base.txt dev/reviews/drawlaw-rv-route.R base base
  bash $R $O/pool-lane.txt dev/reviews/drawlaw-rv-pool.R $LIB lane
  bash $R $O/pool-base.txt dev/reviews/drawlaw-rv-pool.R base base
  for c in lognormal lognormal2 negbin gamma weibull pglmm zip zinb poisx; do
    bash $R $O/heavy-$c.txt dev/reviews/drawlaw-rv-heavy.R $LIB $c 1 20
  done
  bash $R $O/order.txt dev/reviews/drawlaw-rv-order.R $LIB S0.1:16 S0.1:24 S0.2:8 slpw:14 slpw:18 slp10:10
}
slotA > $O/slotA.log 2>&1 &
pa=$!
slotB > $O/slotB.log 2>&1 &
pb=$!
wait $pa $pb
echo "DRAWLAW-RV done $(date)"
