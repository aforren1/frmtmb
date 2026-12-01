#!/usr/bin/env bash
# Short check 2 of 0.85.0: the test file on the installed code and on two
# in-session mutants, one R process at a time.
. /c/Users/adf44/source/r/frmtmb-wt-rel085/dev/rel085-env.sh
export R_PARALLEL_PORT=11951
O=/c/Users/adf44/source/r/frmtmb-wt-rel085/dev/reviews/rel085-review-out
for a in none preb prel1; do
  "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" /c/Users/adf44/source/r/frmtmb-wt-rel085/dev/reviews/rel085-short2-mutate.R $a > "$O/short2-$a.txt" 2>&1
  echo "arm $a exit $?"
done
echo "SHORT2 RUN END"
