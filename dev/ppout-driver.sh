#!/usr/bin/env bash
# Lane ppout's one detached driver: the before arm of the new and changed
# test files, every suite one file per process (two at a time), the
# sessions of every package, and the OpenBLAS LAPACK pass of the new
# tests. Usage: nohup bash dev/ppout-driver.sh > dev/ppout-out/driver.log 2>&1 &
# The final line is "PPOUT DRIVER DONE".
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-ppout
OUT=$WT/dev/ppout-out
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RUN=$WT/dev/ppout-run-tests.R
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$WT/dev/stan-cache
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
: "${TMP:?TMP is unset}"
N=2
echo "PPOUT DRIVER START $(date)"

# run "<pkg> <file>" lines of $1 into directory $2, N at a time
run_list() {
  local list="$1" dir="$2"
  rm -rf "$dir"; mkdir -p "$dir"
  while read -r p f; do
    [ -n "$p" ] || continue
    while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 2; done
    ( "$RS" "$RUN" "$p" "$f" > "$dir/$p--$(basename "$f" .R).txt" 2>&1 ) &
  done < "$list"
  wait
  local want ran
  want=$(grep -c . "$list"); ran=$(grep -l "^RESULT" "$dir"/*.txt | wc -l)
  echo "$(basename "$dir") ran $ran of $want"
}

testdir() {
  if [ "$1" = frmtmb ]; then echo "$WT/tests/testthat"
  else echo "$WT/extensions/$1/tests/testthat"; fi
}

# 1. the before arm: the base build with brms 2.24.0
B=$OUT/before.jobs
: > "$B"
for f in test-pp-output.R; do echo "frmtmb $(testdir frmtmb)/$f" >> "$B"; done
for f in test-pp-output.R test-draws-spellings.R test-loo.R \
         test-draws-methods.R; do
  echo "frmtmb.sample $(testdir frmtmb.sample)/$f" >> "$B"
done
PPOUT_ARM=before run_list "$B" "$OUT/before-files"

# 2. every suite, built from the test directories now
J=$OUT/suite.jobs
: > "$J"
for p in frmtmb frmtmb.sample frmtmb.coupling frmtmb.eam frmtmb.latent \
         frmtmb.learn frmtmb.ode frmtmb.survival frmtmb.spatial; do
  for f in "$(testdir "$p")"/test-*.R; do echo "$p $f" >> "$J"; done
done
run_list "$J" "$OUT/suite-files"

# 3. sessions, three orders per package
S=$OUT/sessions
rm -rf "$S"; mkdir -p "$S"
for p in frmtmb frmtmb.sample frmtmb.coupling frmtmb.eam frmtmb.latent \
         frmtmb.learn frmtmb.ode frmtmb.survival frmtmb.spatial; do
  for o in forward reverse preload; do
    while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 2; done
    ( "$RS" "$WT/dev/ppout-run-session.R" "$p" "$o" "$(testdir "$p")" \
        > "$S/$p--$o.txt" 2>&1 ) &
  done
done
wait
echo "sessions ran $(grep -l "^SESSION" "$S"/*.txt | wc -l) of 27"

# 4. OpenBLAS 0.3.26 with LAPACK on the new and changed test files
bash "$WT/dev/ciharden-openblas.sh" 0.3.26 lapack > "$OUT/openblas-build.txt" 2>&1 &&
  {
    RS="$WT/dev/ciharden-out/Rob0.3.26-lapack/bin/x64/Rscript.exe"
    O=$OUT/openblas.jobs
    : > "$O"
    echo "frmtmb $(testdir frmtmb)/test-pp-output.R" >> "$O"
    for f in test-pp-output.R test-loo.R test-draws-spellings.R; do
      echo "frmtmb.sample $(testdir frmtmb.sample)/$f" >> "$O"
    done
    run_list "$O" "$OUT/openblas-files"
  }
echo "PPOUT DRIVER DONE $(date)"
