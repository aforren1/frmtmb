#!/usr/bin/env bash
# Review of the flat fix: probe1 (fixed), probe5, then the cost summary.
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export NOT_CRAN=true TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/rel089-flatfix/review/out
"$R" dev/rel089-flatfix/review/probe1.R > $O/probe1.log 2>&1 &
pa=$!
"$R" dev/rel089-flatfix/review/probe5.R > $O/probe5.log 2>&1 &
pb=$!
wait $pa $pb
"$R" dev/rel089-flatfix/review/costsum.R > dev/rel089-flatfix/review/costsum.log 2>&1
echo "REVIEW PROBE DRIVER 2 DONE $(date '+%F %T')"
