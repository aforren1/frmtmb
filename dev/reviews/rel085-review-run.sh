#!/usr/bin/env bash
# Release review of 0.85.0: run the probe parts one R process at a time.
#   bash dev/reviews/rel085-review-run.sh <part ...>
. /c/Users/adf44/source/r/frmtmb-wt-rel085/dev/rel085-env.sh
O=/c/Users/adf44/source/r/frmtmb-wt-rel085/dev/reviews/rel085-review-out
export R_PARALLEL_PORT=${R_PARALLEL_PORT:-11931}
for p in "$@"; do
  "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" /c/Users/adf44/source/r/frmtmb-wt-rel085/dev/reviews/rel085-review-probe.R $p > "$O/probe-$p.txt" 2>&1
  echo "part $p exit $?"
done
echo "RUN END"
