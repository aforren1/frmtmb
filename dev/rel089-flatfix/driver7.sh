#!/usr/bin/env bash
# rel089 flat fix, V1 to V3 (the objective route withdrawn): the 25-file
# focus set, accept.R on the six cases (out/accept7/), probe-tests.R over
# the 11 files and test-cert-flat.R (out/v6/, which reading stood), and
# (no control rerun: V2 can only keep a flag)
# two R processes at a time. Final line "FLATFIX DRIVER7 DONE".
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/rel089-flatfix/out
echo "== focus $(date +%T)"
NOT_CRAN=true bash dev/release/run-par.sh rel089-flatfix-focus7 $O/focus4.jobs 2 | tail -1
echo "== accept7 $(date +%T)"
mkdir -p $O/accept7 $O/accept7-log $O/accept7c $O/accept7c-log
run() {
  for id in $1; do
    "$R" dev/rel089-flatfix/accept.R "$id" 20 $O/accept7 > "$O/accept7-log/$id.log" 2>&1
    echo "$id rc=$?"
  done
}
run "d-alias-ri-reml d-nl-ridge-weakprior d-nl-pole-ownside" &
pa=$!
run "d-gp-hbypois d-gp-hsgp-sigz n-skewn-three-bodies" &
pb=$!
wait $pa $pb
echo "== probe v6 $(date +%T)"
bash dev/rel089-flatfix/probe-driver.sh v7 | tail -1
echo "FLATFIX DRIVER7 DONE $(date '+%F %T')"
