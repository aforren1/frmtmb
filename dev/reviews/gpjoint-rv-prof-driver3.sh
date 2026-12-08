#!/bin/bash
# Reviewer of lane gpjoint: profile-stop hunt part 3, after prof-multi's R
# process ends: lower noise on the multimodal curve, then small n and other
# families.
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
O=dev/reviews/gpjoint-rv-out
R() { bash dev/gpjoint-run.sh "$@"; }
while kill -0 2035037 2>/dev/null; do sleep 15; done
echo "START $(date +%H:%M:%S)"
R $O/prof-x.log dev/reviews/gpjoint-rv-prof3.R gx01,gx005,gbyx 1:25 "c(50, 60, 70)" multi,two
R $O/prof-small.log dev/reviews/gpjoint-rv-prof3.R gsmall 1:8 "c(15, 20, 25)"
R $O/prof-fam.log dev/reviews/gpjoint-rv-prof3.R lnorm,stud,gam3,nb,beta,gtwo,gby,gre,aniso 1:3 "c(30, 60)"
echo "PROF DRIVER3 DONE $(date +%H:%M:%S)"
