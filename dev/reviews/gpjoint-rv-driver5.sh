#!/bin/bash
# Reviewer of lane gpjoint: confirm the 20-nat stop's short rows on both
# builds, then the other-family hunt.
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
O=dev/reviews/gpjoint-rv-out
R() { bash dev/gpjoint-run.sh "$@"; }
echo "START $(date +%H:%M:%S)"
R $O/confirm-base.log dev/reviews/gpjoint-rv-confirm.R base gx01:multi:60:18,gx005:multi:60:12
R $O/confirm-lane.log dev/reviews/gpjoint-rv-confirm.R lane gx01:multi:60:18,gx005:multi:60:12
echo "CONFIRM DONE $(date +%H:%M:%S)"
R $O/prof-fam.log dev/reviews/gpjoint-rv-prof3.R lnorm,stud,gam3,nb,beta,gtwo,gby,gre,aniso 1:3 "c(30, 60)"
echo "DRIVER5 DONE $(date +%H:%M:%S)"
