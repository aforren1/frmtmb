#!/usr/bin/env bash
# Lane ppout, fix round 1: wait for the running R CMD check (PID given),
# install the fixed core and frmtmb.sample, rerun the changed test files
# (two at a time), the pp-output files under OpenBLAS 0.3.26 with
# LAPACK, the timings on the installed build, then R CMD check of both.
# Usage: nohup bash dev/ppout-fix1-driver.sh <check pid> \
#          > dev/ppout-out/fix1-driver.log 2>&1 &
# The final line is "PPOUT FIX1 DONE".
set -u
WAITPID="$1"
WT=C:/Users/adf44/source/r/frmtmb-wt-ppout
OUT=$WT/dev/ppout-out
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RUN=$WT/dev/ppout-run-tests.R
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$WT/dev/stan-cache
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
N=2
echo "PPOUT FIX1 START $(date)"
while tasklist //FI "PID eq $WAITPID" 2>/dev/null | grep -q " $WAITPID "; do
  sleep 20
done
echo "previous check ended $(date)"
grep -h "^Status:" "$WT"/dev/ppout-check/*.Rcheck/00check.log

bash "$WT/dev/ppout-install.sh" frmtmb.sample > "$OUT/fix1-install.txt" 2>&1
tail -1 "$OUT/fix1-install.txt"

run_list() {
  local list="$1" dir="$2"
  rm -rf "$dir"; mkdir -p "$dir"
  while read -r p f; do
    [ -n "$p" ] || continue
    while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 2; done
    ( "$RS" "$RUN" "$p" "$f" > "$dir/$p--$(basename "$f" .R).txt" 2>&1 ) &
  done < "$list"
  wait
  echo "$(basename "$dir") ran $(grep -l "^RESULT" "$dir"/*.txt | wc -l) of $(grep -c . "$list")"
  grep -h "^RESULT" "$dir"/*.txt
}
T=$WT/tests/testthat
S=$WT/extensions/frmtmb.sample/tests/testthat
J=$OUT/fix1.jobs
{
  echo "frmtmb $T/test-pp-output.R"
  for f in test-pp-output.R test-draws-spellings.R test-loo.R \
           test-draws-methods.R; do echo "frmtmb.sample $S/$f"; done
} > "$J"
run_list "$J" "$OUT/fix1-files"

bash "$WT/dev/ciharden-openblas.sh" 0.3.26 lapack > "$OUT/fix1-openblas-build.txt" 2>&1 &&
  {
    RS="$WT/dev/ciharden-out/Rob0.3.26-lapack/bin/x64/Rscript.exe"
    O=$OUT/fix1-openblas.jobs
    { echo "frmtmb $T/test-pp-output.R"
      echo "frmtmb.sample $S/test-pp-output.R"; } > "$O"
    run_list "$O" "$OUT/fix1-openblas-files"
    RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
  }
rm -rf "$WT/dev/ciharden-out"

# timings on the installed build (the arm reads the lane library)
"$RS" "$WT/dev/ppout-perf.R" installed > "$OUT/perf-installed.txt" 2>&1
grep TIMING "$OUT/perf-installed.txt"

bash "$WT/dev/ppout-check.sh" > "$OUT/fix1-check.log" 2>&1
tail -3 "$OUT/fix1-check.log"
echo "PPOUT FIX1 DONE $(date)"
