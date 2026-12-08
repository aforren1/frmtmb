#!/usr/bin/env bash
# Lane gpdraw fix round, final driver, at most two R processes at once:
#  0. Roxygenise and install the lane build.
#  1. The gp and predict test files (core test-gp*.R, test-predict*.R) on
#     OpenBLAS 0.3.26 and 0.3.32 with LAPACK (the reference BLAS run is in
#     step 3).
#  2. The review's renA (d1, d2), renA3 (d2), closed (d1, d2) and poisson
#     ESS (60, 200) scripts and the new-level check on the fixed build.
#  3. The core plain tier, one file per process, plus frmtmb.sample's files
#     that fit gp().
#  4. R CMD check --as-cran of core, in dev/gpdraw-check/.
# Log: dev/gpdraw-out/fix1-final.txt; last line "FIX1 FINAL DONE <date>".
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
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"

bash dev/gpdraw-install.sh > $O/fix1-final-install.txt 2>&1
tail -2 $O/fix1-final-install.txt

# 1. OpenBLAS
GPF=$(ls tests/testthat/test-gp*.R tests/testthat/test-predict*.R)
echo "gp/predict files: $(echo $GPF | wc -w)"
for v in 0.3.26 0.3.32; do
  echo "== openblas $v lapack $(date)"
  bash dev/ciharden-openblas.sh "$v" lapack > $O/fix1-ob-build-$v.txt 2>&1
  tail -3 $O/fix1-ob-build-$v.txt
  RSO="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
  if [ ! -x "$RSO" ]; then echo "no OpenBLAS R for $v"; continue; fi
  set -- $GPF
  half=$(( ($# + 1) / 2 ))
  ( i=0; for f in $GPF; do i=$((i + 1)); [ $i -le $half ] || continue
      "$RSO" dev/release/run-tests.R frmtmb "$f" \
        > "$O/fix1-ob-$v-$(basename "$f" .R).txt" 2>&1; done ) &
  ( i=0; for f in $GPF; do i=$((i + 1)); [ $i -gt $half ] || continue
      "$RSO" dev/release/run-tests.R frmtmb "$f" \
        > "$O/fix1-ob-$v-$(basename "$f" .R).txt" 2>&1; done ) &
  wait
  for f in $GPF; do
    grep -h "^RESULT\|^DETAIL\|LOADERROR" "$O/fix1-ob-$v-$(basename "$f" .R).txt"
  done
done
rm -rf dev/ciharden-out
echo "openblas scratch removed: $([ -d dev/ciharden-out ] && echo no || echo yes)"

# 2. the review's scripts on the fixed build
echo "== review scripts $(date)"
( "$RS" dev/reviews/gpdraw-rv-renA.R lane d1 4000 > $O/fix1f-renA-d1.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-renA3.R lane d2 2000 > $O/fix1f-renA3-d2.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-closed.R lane d1 4000 > $O/fix1f-closed-d1.txt 2>&1
  "$RS" dev/gpdraw-newlev.R lane d1 4000 > $O/fix1f-newlev-d1.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-pois-ess.R lane 60 8000 3000000 > $O/fix1f-pois-ess-60.txt 2>&1 ) &
( "$RS" dev/reviews/gpdraw-rv-renA.R lane d2 4000 > $O/fix1f-renA-d2.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-closed.R lane d2 4000 > $O/fix1f-closed-d2.txt 2>&1
  "$RS" dev/gpdraw-newlev.R lane d2 4000 > $O/fix1f-newlev-d2.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-pois-ess.R lane 200 8000 3000000 > $O/fix1f-pois-ess-200.txt 2>&1
  "$RS" dev/reviews/gpdraw-rv-time.R lane 500 50 > $O/fix1f-time-500.txt 2>&1 ) &
wait
grep -h "^TIME\|^RENA\|^MOVE\|^Z \|^NEWLEV\|^POISFIX" $O/fix1f-*.txt | cut -c1-200

# 3. the core plain tier and frmtmb.sample's gp files
echo "== plain tier $(date)"
L=$O/fix1-jobs.txt
: > $L
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> $L; done
for f in $(grep -l "gp(" extensions/frmtmb.sample/tests/testthat/test-*.R); do
  echo "frmtmb.sample $f" >> $L
done
echo "jobs: $(wc -l < $L)"
bash dev/release/run-par.sh gpdraw-fix1 $L 2
grep "^RESULT" dev/release/gpdraw-fix1.log | grep -v "fail=0 err=0" || true
grep -h "^NO RESULT" dev/release/gpdraw-fix1.log || true

# 4. R CMD check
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
cp dev/gpdraw-check/frmtmb.Rcheck/00check.log dev/gpdraw-check/00check.log 2>/dev/null
rm -rf dev/gpdraw-check/frmtmb.Rcheck dev/gpdraw-check/frmtmb_*.tar.gz
echo "FIX1 FINAL DONE $(date)"
