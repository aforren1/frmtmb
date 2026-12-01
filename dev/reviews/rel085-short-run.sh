#!/usr/bin/env bash
# Short check of the 0.85.0 fix round: one R process.
. /c/Users/adf44/source/r/frmtmb-wt-rel085/dev/rel085-env.sh
export R_PARALLEL_PORT=11941
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" /c/Users/adf44/source/r/frmtmb-wt-rel085/dev/reviews/rel085-short-probe.R > /c/Users/adf44/source/r/frmtmb-wt-rel085/dev/reviews/rel085-review-out/short-probe.txt 2>&1
echo "SHORT RUN END $?"
