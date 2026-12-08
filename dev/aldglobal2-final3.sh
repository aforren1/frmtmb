#!/usr/bin/env bash
# Lane aldglobal2: the final runs after fix round 1, one after another,
# never more than two R processes:
#   0. roxygenise and reinstall the lane library;
#   1. the refused-attempt timings and design E at 20000 rows (cap);
#   2. the touched test files, lane then base;
#   3. every test file of core and the eight extensions (gated tier on);
#   4. every suite in one session, three orders;
#   5. the ALD and quadrature test files under OpenBLAS 0.3.26 and
#      0.3.32 (LAPACK);
#   6. R CMD check --as-cran on core in dev/aldglobal2-check/.
#   nohup bash dev/aldglobal2-final3.sh > dev/aldglobal2-out/final3.txt 2>&1 &
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-aldglobal2
LIB=C:/Users/adf44/source/r/wt-aldglobal2-lib
BASE=C:/Users/adf44/source/r/rellib-r27
cd "$ROOT"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/aldglobal2-out
echo "FINAL3 start $(date)"

# 0
bash dev/aldglobal2-install.sh > $O/install14.txt 2>&1
tail -1 $O/install14.txt
grep -q "INSTALL DONE" $O/install14.txt || { echo "FINAL3 STOP: install failed"; exit 1; }
echo "STEP0 DONE $(date)"

# 1
"$R" dev/aldglobal2-refusetime.R lane > $O/refusetime2-lane.txt 2>&1 &
"$R" dev/reviews/aldglobal2-rv-edge.R lane E1n20000 > $O/edge3-lane.txt 2>&1
wait
grep -h "minimum" $O/refusetime2-lane.txt
tail -4 $O/edge3-lane.txt
echo "STEP1 DONE $(date)"

export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
# 2
printf 'frmtmb tests/testthat/test-ald-fixed.R\nfrmtmb tests/testthat/test-ald-laplace.R\nfrmtmb tests/testthat/test-families-quantile.R\nfrmtmb tests/testthat/test-compat.R\n' > dev/aldglobal2-jobs-key.txt
bash dev/aldglobal2-key.sh key5 > $O/key5-driver.txt 2>&1
cat dev/release/aldglobal2-key5-lane.log dev/release/aldglobal2-key5-base.log
echo "STEP2 DONE $(date)"

export FRMTMB_RELLIB="$LIB;$BASE"
# 3
J=dev/aldglobal2-jobs-all.txt
: > "$J"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$J"; done
for p in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn frmtmb.ode \
         frmtmb.sample frmtmb.spatial frmtmb.survival; do
  for f in extensions/$p/tests/testthat/test-*.R; do echo "$p $f" >> "$J"; done
done
echo "jobs: $(wc -l < "$J")"
bash dev/release/run-par.sh aldglobal2-all3 "$J" 2
tail -1 dev/release/aldglobal2-all3.log
echo "STEP3 DONE $(date)"

# 4
bash dev/release/run-sessions.sh aldglobal2-sess3 2
tail -1 dev/release/aldglobal2-sess3.log
echo "STEP4 DONE $(date)"

# 5
OBF="test-ald-fixed.R test-ald-laplace.R test-families-quantile.R test-quad-anchor.R test-quad-escape-record.R test-quadrature-defects.R test-quadrature-nested.R"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh "$v" lapack > "$O/ob3-build-$v.txt" 2>&1
  RS="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
  for f in $OBF; do
    while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
    ( "$RS" dev/release/run-tests.R frmtmb "tests/testthat/$f" > "$O/ob3-$v-$f.txt" 2>&1 ) &
  done
  wait
  for f in $OBF; do
    echo "$v: $(grep -a "^RESULT" "$O/ob3-$v-$f.txt" || echo "NO RESULT $f")"
  done
done
rm -rf dev/ciharden-out
echo "STEP5 DONE $(date)"

# 6
OUT="$ROOT/dev/aldglobal2-check"
RC="/c/Program Files/R/R-4.6.1/bin/R.exe"
(
  export R_LIBS="$LIB;$BASE;C:/Users/adf44/AppData/Local/R/win-library/4.6"
  export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
  export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
  export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
  unset FRMTMB_BRMS_FIT_TESTS FRMTMB_RELLIB
  rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"
  "$RC" CMD build "$ROOT" > build-frmtmb.txt 2>&1
  t=$(ls -t frmtmb_*.tar.gz 2>/dev/null | head -1)
  if [ -n "$t" ]; then
    "$RC" CMD check --as-cran "$(cygpath -m "$OUT")/$t" > check-frmtmb.txt 2>&1
  else echo "NO TARBALL" > check-frmtmb.txt; fi
  cp check-frmtmb.txt "$ROOT/$O/check3-frmtmb.txt"
  [ -f frmtmb.Rcheck/tests/testthat.Rout.fail ] &&
    cp frmtmb.Rcheck/tests/testthat.Rout.fail "$ROOT/$O/check3-testthat.Rout.fail.txt"
  echo "check: $(grep -a "^Status" check-frmtmb.txt)"
)
rm -rf "$OUT"
echo "STEP6 DONE $(date)"
echo "FINAL3 DONE"
