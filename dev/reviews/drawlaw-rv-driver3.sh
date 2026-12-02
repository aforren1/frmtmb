#!/usr/bin/env bash
# Review of lane drawlaw, fix round 1 on wt-drawlaw-lib-fr1: two slots,
# one R process each, one after another.
set -u
ROOT=C:/Users/adf44/source/r/frmtmb-wt-drawlaw
cd "$ROOT" || exit 1
R=dev/reviews/drawlaw-rv-run.sh
O=dev/reviews/drawlaw-rv-out
FR1=C:/Users/adf44/source/r/wt-drawlaw-lib-fr1
slotA() {
  bash $R $O/fr1k-zinb.txt dev/reviews/drawlaw-rv-fr1k.R $FR1 zinb 1 20
  bash $R $O/fr1k-mpois.txt dev/reviews/drawlaw-rv-fr1k.R $FR1 mixture_poisson:boundary 1 40
  bash $R $O/fr1k-mgaus.txt dev/reviews/drawlaw-rv-fr1k.R $FR1 mixture_gaussian:boundary 1 40
  bash $R $O/fr1k-mcum.txt dev/reviews/drawlaw-rv-fr1k.R $FR1 mixture_cumulative:interior 1 20
}
slotB() {
  bash $R $O/route-fr1.txt dev/reviews/drawlaw-rv-route.R $FR1 fr1
  bash $R $O/cmp2.txt dev/reviews/drawlaw-rv-cmp2.R
  bash $R $O/hist-fr1.txt dev/reviews/drawlaw-rv-hist.R $FR1
  bash $R $O/hist-base.txt dev/reviews/drawlaw-rv-hist.R base
  bash $R $O/brms2.txt dev/reviews/drawlaw-rv-brms.R $FR1 pslope:14 pslope:23 pslope:27 bslope:24 bslope:43
}
slotA > $O/slotA3.log 2>&1 &
pa=$!
slotB > $O/slotB3.log 2>&1 &
pb=$!
wait $pa $pb
echo "DRAWLAW-RV3 done $(date)"
