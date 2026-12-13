#!/usr/bin/env bash
# rel089 flat fix, the objective route (cert_flat_confirm()): the 25-file
# focus set, accept.R on the six cases (out/accept6/), probe-tests.R over
# the 11 files and test-cert-flat.R (out/v6/, which reading stood), and
# accept.R on the CONTROL and NOREPRO ids at draws 0 to 4 (out/accept6c/),
# two R processes at a time. Final line "FLATFIX DRIVER6 DONE".
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/rel089-flatfix/out
echo "== focus $(date +%T)"
NOT_CRAN=true bash dev/release/run-par.sh rel089-flatfix-focus6 $O/focus4.jobs 2 | tail -1
echo "== accept6 $(date +%T)"
mkdir -p $O/accept6 $O/accept6-log $O/accept6c $O/accept6c-log
run() {
  for id in $1; do
    "$R" dev/rel089-flatfix/accept.R "$id" 20 $O/accept6 > "$O/accept6-log/$id.log" 2>&1
    echo "$id rc=$?"
  done
}
run "d-alias-ri-reml d-nl-ridge-weakprior d-nl-pole-ownside" &
pa=$!
run "d-gp-hbypois d-gp-hsgp-sigz n-skewn-three-bodies" &
pb=$!
wait $pa $pb
echo "== probe v6 $(date +%T)"
bash dev/rel089-flatfix/probe-driver.sh v6 | tail -1
echo "== controls $(date +%T)"
lane() {
  awk -v p="$1" 'NR % 2 == p' dev/rel089-flatfix/ids-control.txt | while read -r id; do
    "$R" dev/rel089-flatfix/accept.R "$id" 5 $O/accept6c > "$O/accept6c-log/$id.log" 2>&1
  done
}
lane 0 &
pa=$!
lane 1 &
pb=$!
wait $pa $pb
echo "controls files: $(ls $O/accept6c/*.tsv | wc -l)"
echo "FLATFIX DRIVER6 DONE $(date '+%F %T')"
