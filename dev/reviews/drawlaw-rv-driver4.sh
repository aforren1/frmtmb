#!/usr/bin/env bash
# Review of lane drawlaw, fix round 2 on wt-drawlaw-lib: two slots, one R
# process each, one after another.
set -u
ROOT=C:/Users/adf44/source/r/frmtmb-wt-drawlaw
cd "$ROOT" || exit 1
R=dev/reviews/drawlaw-rv-run.sh
O=dev/reviews/drawlaw-rv-out
LIB=C:/Users/adf44/source/r/wt-drawlaw-lib
( bash $R $O/fr2-prefix.txt dev/reviews/drawlaw-rv-fr2.R $LIB ) > $O/slotA4.log 2>&1 &
pa=$!
( bash $R $O/hist-fr2.txt dev/reviews/drawlaw-rv-hist.R $LIB
  bash $R $O/route-fr2.txt dev/reviews/drawlaw-rv-route.R $LIB fr2
  bash $R $O/cmp3.txt dev/reviews/drawlaw-rv-cmp3.R ) > $O/slotB4.log 2>&1 &
pb=$!
wait $pa $pb
echo "DRAWLAW-RV4 done $(date)"
