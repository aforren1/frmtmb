#!/usr/bin/env bash
# Lane ppout, fix round 1b: install the arg_desc and extraDistr fixes,
# rerun frmtmb.sample's test-pp-output and test-loo, check frmtmb.sample.
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-ppout
OUT=$WT/dev/ppout-out
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$WT/dev/stan-cache NOT_CRAN=true
echo "PPOUT FIX1B START $(date)"
bash "$WT/dev/ppout-install.sh" frmtmb.sample > "$OUT/fix1b-install.txt" 2>&1
tail -1 "$OUT/fix1b-install.txt"
S=$WT/extensions/frmtmb.sample/tests/testthat
for f in test-pp-output.R test-loo.R; do
  "$RS" "$WT/dev/ppout-run-tests.R" frmtmb.sample "$S/$f" > "$OUT/fix1b-$f.txt" 2>&1
  grep -a "^RESULT\|^DETAIL" "$OUT/fix1b-$f.txt"
done
bash "$WT/dev/ppout-check2.sh" > "$OUT/fix1b-check.log" 2>&1
tail -3 "$OUT/fix1b-check.log"
echo "PPOUT FIX1B DONE $(date)"
