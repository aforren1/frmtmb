#!/usr/bin/env bash
# Lane aldglobal2: the final runs after the user's decisions of
# 2026-12-05, one after another, never more than two R processes:
#   1. the multi-start table on the final build (lane; base is ms1);
#   2. the roundings (quantile model and the quantile_elf route);
#   3. the unchanged quantile_elf fits, base against lane;
#   4. the key test files, lane then base;
#   5. every test file of core and the eight extensions (gated tier on);
#   6. every suite in one session, three orders;
#   7. the reached test files under OpenBLAS 0.3.26 and 0.3.32 (LAPACK);
#   8. R CMD check --as-cran on core in dev/aldglobal2-check/.
#   nohup bash dev/aldglobal2-final2.sh > dev/aldglobal2-out/final2.txt 2>&1 &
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
echo "FINAL2 start $(date)"

# 1
"$R" dev/aldglobal2-multistart.R lane E 1:40 > $O/ms2-lane-E.txt 2>&1 &
"$R" dev/aldglobal2-multistart.R lane Q,B,T,W 1:20 > $O/ms2-lane-QBTW.txt 2>&1
wait
grep -h SUMMARY $O/ms2-lane-E.txt $O/ms2-lane-QBTW.txt
echo "STEP1 DONE $(date)"

# 2
"$R" dev/aldglobal2-ulps.R lane "c(18, 2, 22)" > $O/ulps2-lane.txt 2>&1 &
"$R" dev/aldglobal2-elfulps.R lane > $O/elfulps-lane.txt 2>&1
wait
grep -h "proved global\|smoothing" $O/ulps2-lane.txt $O/elfulps-lane.txt
echo "STEP2 DONE $(date)"

# 3
"$R" dev/aldglobal2-elfsame.R base > $O/elfsame-base.txt 2>&1 &
"$R" dev/aldglobal2-elfsame.R lane > $O/elfsame-lane.txt 2>&1
wait
echo "STEP3 same lines: $(diff <(grep -v "^lib:" $O/elfsame-base.txt) <(grep -v "^lib:" $O/elfsame-lane.txt) > /dev/null && echo TRUE || echo FALSE)"

export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
# 4
printf 'frmtmb tests/testthat/test-ald-fixed.R\nfrmtmb tests/testthat/test-ald-laplace.R\nfrmtmb tests/testthat/test-families-quantile.R\nfrmtmb tests/testthat/test-compat.R\n' > dev/aldglobal2-jobs-key.txt
bash dev/aldglobal2-key.sh key3 > $O/key3-driver.txt 2>&1
cat dev/release/aldglobal2-key3-lane.log dev/release/aldglobal2-key3-base.log
echo "STEP4 DONE $(date)"

export FRMTMB_RELLIB="$LIB;$BASE"
# 5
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
echo "STEP5 DONE $(date)"

# 6
bash dev/release/run-sessions.sh aldglobal2-sess 2
tail -1 dev/release/aldglobal2-sess.log
echo "STEP6 DONE $(date)"

# 7
OBF="test-ald-fixed.R test-ald-laplace.R test-families-quantile.R test-quad-anchor.R"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh "$v" lapack > "$O/ob-build-$v.txt" 2>&1
  RS="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
  for f in $OBF; do
    while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
    ( "$RS" dev/release/run-tests.R frmtmb "tests/testthat/$f" > "$O/ob$v-$f.txt" 2>&1 ) &
  done
  wait
  for f in $OBF; do
    echo "$v: $(grep -a "^RESULT" "$O/ob$v-$f.txt" || echo "NO RESULT $f")"
  done
done
rm -rf dev/ciharden-out
echo "STEP7 DONE $(date)"

# 8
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
  cp check-frmtmb.txt "$ROOT/$O/check-frmtmb.txt"
  [ -f frmtmb.Rcheck/tests/testthat.Rout.fail ] &&
    cp frmtmb.Rcheck/tests/testthat.Rout.fail "$ROOT/$O/check-testthat.Rout.fail.txt"
  echo "check: $(grep -a "^Status" check-frmtmb.txt)"
)
rm -rf "$OUT"
echo "STEP8 DONE $(date)"
echo "FINAL2 DONE"
