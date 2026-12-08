#!/usr/bin/env bash
# Lane gpdraw final driver, at most two R processes at once:
#  0. Roxygenise and install the lane build.
#  1. OpenBLAS 0.3.26 and 0.3.32 with LAPACK (dev/ciharden-openblas.sh):
#     the gp draw test files and the ulp perturbations on each.
#  2. Every suite (core and the eight extensions), one file per process,
#     two at a time (dev/release/run-par.sh), NOT_CRAN=true.
#  3. The gated brms files that fit a gp() model, FRMTMB_BRMS_FIT_TESTS=true.
#  4. Every suite in one session, three orders (dev/release/run-sessions.sh).
#  5. R CMD check --as-cran of core, in dev/gpdraw-check/.
# Logs: dev/gpdraw-out/final-*.txt, dev/release/gpdraw-*.log; last line
# "FINAL DONE".
cd "$(dirname "$0")/.."
ROOT="$(pwd)"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
O=dev/gpdraw-out
LIB=C:/Users/adf44/source/r/wt-gpdraw-lib
R27=C:/Users/adf44/source/r/rellib-r27
export FRMTMB_RELLIB="$LIB;$R27"
export NOT_CRAN=true
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
GPF="tests/testthat/test-gp-draw-inner.R tests/testthat/test-gp-predict-draw.R tests/testthat/test-predict-re-uncertainty.R"

bash dev/gpdraw-install.sh > $O/final-install.txt 2>&1
tail -2 $O/final-install.txt

# 1. OpenBLAS
for v in 0.3.26 0.3.32; do
  echo "== openblas $v lapack $(date)"
  bash dev/ciharden-openblas.sh "$v" lapack > $O/final-ob-build-$v.txt 2>&1
  tail -3 $O/final-ob-build-$v.txt
  RSO="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
  if [ ! -x "$RSO" ]; then echo "no OpenBLAS R for $v"; continue; fi
  ( for f in $GPF; do
      "$RSO" dev/release/run-tests.R frmtmb "$f" \
        > "$O/final-ob-$v-$(basename "$f" .R).txt" 2>&1
    done ) &
  "$RSO" dev/gpdraw-ulp.R lane "openblas$v" > $O/final-ob-$v-ulp.txt 2>&1 &
  wait
  for f in $GPF; do
    grep -h "^RESULT\|^DETAIL" "$O/final-ob-$v-$(basename "$f" .R).txt"
  done
  grep -h "^lib\|^ULPSUM" $O/final-ob-$v-ulp.txt
done
rm -rf dev/ciharden-out
echo "openblas scratch removed: $([ -d dev/ciharden-out ] && echo no || echo yes)"

# 2. every suite, one file per process
echo "== plain tier $(date)"
L=$O/final-jobs.txt
: > $L
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> $L; done
for p in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn frmtmb.ode \
         frmtmb.sample frmtmb.spatial frmtmb.survival; do
  for f in extensions/$p/tests/testthat/test-*.R; do echo "$p $f" >> $L; done
done
echo "jobs: $(wc -l < $L)"
bash dev/release/run-par.sh gpdraw-plain $L 2
grep -c "fail=0 err=0" dev/release/gpdraw-plain.log
grep "^RESULT" dev/release/gpdraw-plain.log | grep -v "fail=0 err=0" || true
grep -h "^NO RESULT" dev/release/gpdraw-plain.log || true

# 3. gated files that fit gp()
echo "== gated $(date)"
G=$O/final-gated-jobs.txt
: > $G
for f in tests/testthat/test-brms-agreement.R tests/testthat/test-brms-formula-priors.R \
         tests/testthat/test-brms-lik-gp-exact.R tests/testthat/test-brms-likelihood.R \
         tests/testthat/test-brms-parity-defects.R; do
  echo "frmtmb $f" >> $G
done
echo "frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-brms-draws-order.R" >> $G
FRMTMB_BRMS_FIT_TESTS=true bash dev/release/run-par.sh gpdraw-gated $G 2
grep "^RESULT" dev/release/gpdraw-gated.log

# 4. sessions
echo "== sessions $(date)"
bash dev/release/run-sessions.sh gpdraw-sess 2
grep "^SESSION\|LEAK" dev/release/gpdraw-sess.log | head -80

# 5. R CMD check
echo "== check $(date)"
rm -rf dev/gpdraw-check
mkdir -p dev/gpdraw-check
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export R_LIBS="$LIB;$R27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
( cd dev/gpdraw-check && "$R" CMD build "$ROOT" > build.txt 2>&1 \
    && "$R" CMD check --as-cran frmtmb_*.tar.gz > check.txt 2>&1 )
tail -3 dev/gpdraw-check/build.txt
grep -h "^Status\|WARNING\|ERROR\|NOTE" dev/gpdraw-check/check.txt
echo "FINAL DONE $(date)"
