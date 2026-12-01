#!/usr/bin/env bash
# Release review of 0.85.0: parts B and D on lane parity3's library (the
# year slope without slopecenter's centering), one R process at a time.
. /c/Users/adf44/source/r/frmtmb-wt-rel085/dev/rel085-env.sh
O=/c/Users/adf44/source/r/frmtmb-wt-rel085/dev/reviews/rel085-review-out
S=/c/Users/adf44/source/r/frmtmb-wt-rel085/dev/reviews/rel085-review-probe.R
export R_PARALLEL_PORT=11935
for p in B D; do
  "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$S" $p C:/Users/adf44/source/r/wt-parity3-lib > "$O/probe-$p-parity3.txt" 2>&1
  echo "part $p parity3 exit $?"
done
echo "RUN5 END"
