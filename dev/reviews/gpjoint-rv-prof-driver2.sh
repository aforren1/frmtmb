#!/bin/bash
# Reviewer of lane gpjoint: the profile-stop hunt, part 2, after part 1's
# R process (prof-low) ends: the multimodal curve at low noise first.
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
O=dev/reviews/gpjoint-rv-out
R() { bash dev/gpjoint-run.sh "$@"; }
while kill -0 2031328 2>/dev/null; do sleep 15; done
echo "START $(date +%H:%M:%S)"
R $O/prof-multi.log dev/reviews/gpjoint-rv-prof2.R glow,gbylow,gtwolow 6:25 "c(45, 60, 80)" multi,two
R $O/prof-small.log dev/reviews/gpjoint-rv-prof2.R gsmall 1:8 "c(15, 20, 25)"
R $O/prof-fam.log dev/reviews/gpjoint-rv-prof2.R lnorm,stud,gam3,nb,beta,gtwo,gby,gre,aniso 1:3 "c(30, 60)"
echo "PROF DRIVER2 DONE $(date +%H:%M:%S)"
