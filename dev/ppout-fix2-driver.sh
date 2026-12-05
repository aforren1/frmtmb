#!/usr/bin/env bash
# Lane ppout, fix round 2: install core and frmtmb.sample, rerun both
# test-pp-output files (and under OpenBLAS 0.3.26 with LAPACK), the
# reviewer's short2 probe, the installed timings and their values
# against fix round 1, then R CMD check of frmtmb.sample.
# Usage: nohup bash dev/ppout-fix2-driver.sh > dev/ppout-out/fix2-driver.log 2>&1 &
# The final line is "PPOUT FIX2 DONE".
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-ppout
OUT=$WT/dev/ppout-out
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$WT/dev/stan-cache NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
echo "PPOUT FIX2 START $(date)"
bash "$WT/dev/ppout-install.sh" frmtmb.sample > "$OUT/fix2-install.txt" 2>&1
tail -1 "$OUT/fix2-install.txt"
T=$WT/tests/testthat
S=$WT/extensions/frmtmb.sample/tests/testthat
"$RS" "$WT/dev/ppout-run-tests.R" frmtmb "$T/test-pp-output.R" > "$OUT/fix2-core-pp.txt" 2>&1 &
"$RS" "$WT/dev/ppout-run-tests.R" frmtmb.sample "$S/test-pp-output.R" > "$OUT/fix2-sample-pp.txt" 2>&1 &
wait
grep -ah "^lib\|^RESULT\|^DETAIL" "$OUT/fix2-core-pp.txt" "$OUT/fix2-sample-pp.txt"
if bash "$WT/dev/ciharden-openblas.sh" 0.3.26 lapack > "$OUT/fix2-openblas-build.txt" 2>&1; then
  OB="$WT/dev/ciharden-out/Rob0.3.26-lapack/bin/x64/Rscript.exe"
  "$OB" "$WT/dev/ppout-run-tests.R" frmtmb "$T/test-pp-output.R" > "$OUT/fix2-ob-core-pp.txt" 2>&1 &
  "$OB" "$WT/dev/ppout-run-tests.R" frmtmb.sample "$S/test-pp-output.R" > "$OUT/fix2-ob-sample-pp.txt" 2>&1 &
  wait
  head -2 "$OUT/fix2-openblas-build.txt"
  grep -ah "^RESULT\|^DETAIL" "$OUT/fix2-ob-core-pp.txt" "$OUT/fix2-ob-sample-pp.txt"
else
  echo "OPENBLAS BUILD FAILED"; tail -5 "$OUT/fix2-openblas-build.txt"
fi
rm -rf "$WT/dev/ciharden-out"
"$RS" "$WT/dev/reviews/ppout-rv-short2.R" > "$OUT/fix2-short2.txt" 2>&1
grep -a "k=" "$OUT/fix2-short2.txt"
"$RS" "$WT/dev/ppout-perf.R" installed > "$OUT/fix2-perf-installed.txt" 2>&1
grep TIMING "$OUT/fix2-perf-installed.txt"
"$RS" "$WT/dev/ppout-perfdiff2.R" 2>&1 | grep DIFF
bash "$WT/dev/ppout-check2.sh" > "$OUT/fix2-check.log" 2>&1
tail -3 "$OUT/fix2-check.log"
echo "PPOUT FIX2 DONE $(date)"
