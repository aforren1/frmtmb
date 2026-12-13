#!/usr/bin/env bash
# Review of the flat fix, V1 to V3: probe9 in one lane, the 25 focus
# files in the other, one process per file.
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export NOT_CRAN=true TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/rel089-flatfix/review/out/v3
( "$R" dev/rel089-flatfix/review/probe9.R > $O/probe9.log 2>&1; echo "probe9 rc=$? $(date +%T)" ) &
pa=$!
(
  while read -r pkg f; do
    [ -z "$pkg" ] && continue
    "$R" dev/release/run-tests.R "$pkg" "$f" > $O/tests/$pkg--$(basename "$f").txt 2>&1
    echo "test $(basename "$f") rc=$? $(date +%T)"
  done < dev/rel089-flatfix/out/focus4.jobs
) &
pb=$!
wait $pa $pb
grep -h "^RESULT" $O/tests/*.txt
echo "REVIEW V3 DRIVER DONE $(date '+%F %T')"
