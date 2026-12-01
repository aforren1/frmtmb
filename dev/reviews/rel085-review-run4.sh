#!/usr/bin/env bash
# Release review of 0.85.0: part H on rellib-r24.
. /c/Users/adf44/source/r/frmtmb-wt-rel085/dev/rel085-env.sh
O=/c/Users/adf44/source/r/frmtmb-wt-rel085/dev/reviews/rel085-review-out
export R_PARALLEL_PORT=11933
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" /c/Users/adf44/source/r/frmtmb-wt-rel085/dev/reviews/rel085-review-probe.R H > "$O/probe-H.txt" 2>&1
echo "RUN4 END $?"
