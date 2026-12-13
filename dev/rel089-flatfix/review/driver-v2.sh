#!/usr/bin/env bash
# Review of the flat-fix punch list on the final build: lane A runs the
# probes (7, then 6, 5 and 3 again), lane B the 25 focus files, one
# process per file. Two R processes at a time.
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export NOT_CRAN=true TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/rel089-flatfix/review/out/v2
mkdir -p $O/tests
(
  for p in probe7 probe6 probe5 probe3; do
    "$R" dev/rel089-flatfix/review/$p.R > $O/$p.log 2>&1
    echo "$p rc=$? $(date +%T)"
  done
) &
pa=$!
(
  while read -r pkg f; do
    [ -z "$pkg" ] && continue
    "$R" dev/release/run-tests.R "$pkg" "$f" > $O/tests/$pkg--$(basename "$f").txt 2>&1
    echo "test $pkg $(basename "$f") rc=$? $(date +%T)"
  done < dev/rel089-flatfix/out/focus4.jobs
) &
pb=$!
wait $pa $pb
grep -h "^RESULT" $O/tests/*.txt
echo "REVIEW V2 DRIVER DONE $(date '+%F %T')"
