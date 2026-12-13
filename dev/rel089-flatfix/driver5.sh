#!/usr/bin/env bash
# rel089 flat fix, punch-list build (a copy of driver3.sh): the 25 files
# where the flat test acts (focus4.jobs), then
# accept.R on the cases whose verdicts it changed or names (out/accept5/),
# two R processes at a time. Final line "FLATFIX DRIVER5 DONE".
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/rel089-flatfix/out
echo "== focus $(date +%T)"
NOT_CRAN=true bash dev/release/run-par.sh rel089-flatfix-focus5 $O/focus4.jobs 2 | tail -1
echo "== accept3 $(date +%T)"
mkdir -p $O/accept5 $O/accept5-log
run() {
  for id in $1; do
    "$R" dev/rel089-flatfix/accept.R "$id" 20 $O/accept5 > "$O/accept5-log/$id.log" 2>&1
    echo "$id rc=$?"
  done
}
run "d-alias-ri-reml d-nl-ridge-weakprior d-nl-pole-ownside" &
pa=$!
run "d-gp-hbypois d-gp-hsgp-sigz n-skewn-three-bodies" &
pb=$!
wait $pa $pb
echo "FLATFIX DRIVER5 DONE $(date '+%F %T')"
