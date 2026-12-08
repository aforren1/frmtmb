#!/bin/bash
# Reviewer of lane gpjoint: the profile-stop hunt, one R process at a time.
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
O=dev/reviews/gpjoint-rv-out
R() { bash dev/gpjoint-run.sh "$@"; }
echo "START $(date +%H:%M:%S)"
R $O/prof-low.log dev/reviews/gpjoint-rv-prof.R glow,gtwolow,gbylow,gam50 1:5 "c(30, 60)"
R $O/prof-small.log dev/reviews/gpjoint-rv-prof.R gsmall 1:8 "c(15, 20, 25)"
R $O/prof-mid.log dev/reviews/gpjoint-rv-prof.R gtwo,gtwof,gby,gre,aniso 1:3 "c(30, 60)"
R $O/prof-fam.log dev/reviews/gpjoint-rv-prof.R lnorm,stud,gam3,nb,beta,gnoisy 1:3 "c(30, 60)"
echo "PROF DRIVER DONE $(date +%H:%M:%S)"
