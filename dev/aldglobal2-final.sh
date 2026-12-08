#!/usr/bin/env bash
# Lane aldglobal2: the final runs, one after another, never more than two
# R processes at once.
#   1. every test file of core and the eight extensions, one file per
#      process, two at a time, gated tier on (dev/release/run-par.sh);
#   2. every suite in one session, three orders (run-sessions.sh);
#   3. the ald test files under OpenBLAS 0.3.26 and 0.3.32 with LAPACK;
#   4. R CMD check --as-cran on core in dev/aldglobal2-check/.
#   nohup bash dev/aldglobal2-final.sh > dev/aldglobal2-out/final.txt 2>&1 &
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-aldglobal2
LIB=C:/Users/adf44/source/r/wt-aldglobal2-lib
BASE=C:/Users/adf44/source/r/rellib-r27
cd "$ROOT"
mkdir -p dev/aldglobal2-out
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
export FRMTMB_RELLIB="$LIB;$BASE"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
echo "FINAL start $(date)"

# 0. the scale search on the final build, against the base log of
# cost-base-D1000.txt: the same estimates to the last digit
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/aldglobal2-cost.R lane D 1000 1:3 1 > dev/aldglobal2-out/cost3-lane-D1000.txt 2>&1
echo "STEP0 same par as base: $(diff <(grep "par:" dev/aldglobal2-out/cost-base-D1000.txt) <(grep "par:" dev/aldglobal2-out/cost3-lane-D1000.txt) > /dev/null && echo TRUE || echo FALSE)"

# 1. the job list, built from the test directories now
J=dev/aldglobal2-jobs-all.txt
: > "$J"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$J"; done
for p in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn frmtmb.ode \
         frmtmb.sample frmtmb.spatial frmtmb.survival; do
  for f in extensions/$p/tests/testthat/test-*.R; do echo "$p $f" >> "$J"; done
done
echo "jobs: $(wc -l < "$J")"
bash dev/release/run-par.sh aldglobal2-all "$J" 2
tail -1 dev/release/aldglobal2-all.log
echo "STEP1 DONE $(date)"

# 2. sessions
bash dev/release/run-sessions.sh aldglobal2-sess 2
tail -1 dev/release/aldglobal2-sess.log
echo "STEP2 DONE $(date)"

# 3. OpenBLAS with LAPACK
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh "$v" lapack > "dev/aldglobal2-out/ob-build-$v.txt" 2>&1
  RS="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
  for f in test-ald-fixed.R test-ald-laplace.R test-families-quantile.R; do
    while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
    ( "$RS" dev/release/run-tests.R frmtmb "tests/testthat/$f" > "dev/aldglobal2-out/ob$v-$f.txt" 2>&1 ) &
  done
  wait
  for f in test-ald-fixed.R test-ald-laplace.R test-families-quantile.R; do
    echo "$v: $(grep -a "^RESULT" "dev/aldglobal2-out/ob$v-$f.txt" || echo "NO RESULT $f")"
  done
done
rm -rf dev/ciharden-out
echo "STEP3 DONE $(date)"

# 4. R CMD check --as-cran on core
OUT="$ROOT/dev/aldglobal2-check"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
(
  export R_LIBS="$LIB;$BASE;C:/Users/adf44/AppData/Local/R/win-library/4.6"
  export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
  export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
  export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
  unset FRMTMB_BRMS_FIT_TESTS
  rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"
  "$R" CMD build "$ROOT" > build-frmtmb.txt 2>&1
  t=$(ls -t frmtmb_*.tar.gz 2>/dev/null | head -1)
  if [ -n "$t" ]; then
    "$R" CMD check --as-cran "$(cygpath -m "$OUT")/$t" > check-frmtmb.txt 2>&1
  else echo "NO TARBALL" > check-frmtmb.txt; fi
  cp check-frmtmb.txt "$ROOT/dev/aldglobal2-out/check-frmtmb.txt"
  [ -f frmtmb.Rcheck/tests/testthat.Rout.fail ] &&
    cp frmtmb.Rcheck/tests/testthat.Rout.fail "$ROOT/dev/aldglobal2-out/check-testthat.Rout.fail.txt"
  echo "check: $(grep -a "^Status" check-frmtmb.txt)"
)
rm -rf "$OUT"
echo "STEP4 DONE $(date)"
echo "FINAL DONE"
