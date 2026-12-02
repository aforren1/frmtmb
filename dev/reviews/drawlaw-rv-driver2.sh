#!/usr/bin/env bash
# Review of lane drawlaw: second queue. Starts when slot B of the first
# driver has finished (order.txt has its EXIT line), so that at most two
# R processes of the review run at once.
set -u
ROOT=C:/Users/adf44/source/r/frmtmb-wt-drawlaw
cd "$ROOT" || exit 1
R=dev/reviews/drawlaw-rv-run.sh
O=dev/reviews/drawlaw-rv-out
LIB=C:/Users/adf44/source/r/wt-drawlaw-lib
until grep -q "^EXIT" $O/order.txt 2>/dev/null; do sleep 20; done
bash $R $O/cmp.txt dev/reviews/drawlaw-rv-cmp.R
bash $R $O/scale-lane.txt dev/reviews/drawlaw-rv-scale.R $LIB
bash $R $O/scale-base.txt dev/reviews/drawlaw-rv-scale.R base
ids=""
pick() { # <log> <exclude regex> <n>
  grep "fire TRUE wo TRUE" "$1" 2>/dev/null | awk '{print $2}' | grep -Ev "$2" | head -n "$3" | tr '\n' ' '
}
ids="$ids $(pick $O/cov-S0.1.txt '^S0.1:(14|16|24)$' 3)"
ids="$ids $(pick $O/cov-S0.2.txt '^S0.2:8$' 3)"
ids="$ids $(pick $O/cov-pslope.txt '^$' 2)"
ids="$ids $(pick $O/cov-bslope.txt '^$' 2)"
echo "brms ids: $ids"
bash $R $O/brms.txt dev/reviews/drawlaw-rv-brms.R $LIB $ids
echo "DRAWLAW-RV2 done $(date)"
