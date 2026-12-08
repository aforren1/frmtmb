#!/bin/bash
# Reviewer of lane gpjoint: unchanged sweep, roundings, bootstrap, cost,
# approximate-field grid. One R process at a time.
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
O=dev/reviews/gpjoint-rv-out
R() { bash dev/gpjoint-run.sh "$@"; }
echo "START $(date +%H:%M:%S)"
R $O/same-base.log dev/reviews/gpjoint-rv-same.R base $O/same-base.rds
R $O/same-lane.log dev/reviews/gpjoint-rv-same.R lane $O/same-lane.rds
R $O/same-cmp.log dev/reviews/gpjoint-rv-same-cmp.R $O/same-base.rds $O/same-lane.rds
echo "SAME DONE $(date +%H:%M:%S)"
R $O/ulp.log dev/reviews/gpjoint-rv-ulp.R rv:bymix:wig:40:1,rv:bymix:wig:40:2,rv:bymix:wig:40:3,rv:bymix:wig:40:4,rv:zby:wig:40:4,rv:by3:wig:40:1 12
echo "ULP DONE $(date +%H:%M:%S)"
R $O/cost-200-2.log dev/reviews/gpjoint-rv-cost.R 200 2 4
R $O/cost-200-3.log dev/reviews/gpjoint-rv-cost.R 200 3 4
echo "COST200 DONE $(date +%H:%M:%S)"
R $O/boot.log dev/reviews/gpjoint-rv-boot.R 10 2
echo "BOOT DONE $(date +%H:%M:%S)"
R $O/hs-base.log dev/reviews/gpjoint-rv-hs.R base hk5,hk40,hby,hani,hsigz,hpois,hbypois 1:2 "c(40, 80)" 0
R $O/hs-lane.log dev/reviews/gpjoint-rv-hs.R lane hk5,hk40,hby,hani,hsigz,hpois,hbypois 1:2 "c(40, 80)" 1
echo "DRIVER4 DONE $(date +%H:%M:%S)"
