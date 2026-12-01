#!/usr/bin/env bash
# Release review of 0.85.0: part E on rellib-r24, then part F alternating
# the slopecenter lane library and rellib-r24, one R process at a time.
. /c/Users/adf44/source/r/frmtmb-wt-rel085/dev/rel085-env.sh
O=/c/Users/adf44/source/r/frmtmb-wt-rel085/dev/reviews/rel085-review-out
S=/c/Users/adf44/source/r/frmtmb-wt-rel085/dev/reviews/rel085-review-probe.R
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export R_PARALLEL_PORT=11932
"$RS" "$S" E > "$O/probe-E.txt" 2>&1; echo "part E exit $?"
LANE="C:/Users/adf44/source/r/wt-slopecenter-lib;C:/Users/adf44/source/r/rellib-r23"
i=0
for lib in lane r24 lane r24; do
  i=$((i+1))
  if [ $lib = lane ]; then L="C:/Users/adf44/source/r/wt-slopecenter-lib"; else L="C:/Users/adf44/source/r/rellib-r24"; fi
  "$RS" "$S" F "$L" > "$O/probe-F-$i-$lib.txt" 2>&1; echo "part F $i $lib exit $?"
done
echo "RUN2 END"
