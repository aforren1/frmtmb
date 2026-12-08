#!/usr/bin/env bash
# Lane gpdraw, kernel reuse in the joint draw's second field call: the
# allocations of one draw before (the installed build) and after, by the
# function that makes them, with 5 draws compared bitwise; the review's
# timing at 500 positions; the core gp and predict test files (reference
# BLAS, one file per process, two at a time); R CMD check of core.
# Log: dev/gpdraw-out/fix3-final.txt; last line "FIX3 FINAL DONE <date>".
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

echo "== alloc before $(date)"
"$RS" dev/gpdraw-alloc.R before 500 > $O/fix3-alloc-before.txt 2>&1
grep -h "^ALLOC" $O/fix3-alloc-before.txt

bash dev/gpdraw-install.sh > $O/fix3-install.txt 2>&1
tail -2 $O/fix3-install.txt

echo "== alloc after and timing $(date)"
"$RS" dev/gpdraw-alloc.R after 500 before > $O/fix3-alloc-after.txt 2>&1 &
"$RS" dev/reviews/gpdraw-rv-time.R lane 500 50 > $O/fix3-time-500.txt 2>&1 &
wait
grep -h "^ALLOC\|^BITWISE" $O/fix3-alloc-after.txt
grep -h "^TIME" $O/fix3-time-500.txt

echo "== gp and predict files $(date)"
L=$O/fix3-jobs.txt
: > $L
for f in tests/testthat/test-gp*.R tests/testthat/test-predict*.R; do
  echo "frmtmb $f" >> $L
done
echo "jobs: $(wc -l < $L)"
bash dev/release/run-par.sh gpdraw-fix3 $L 2
grep "^RESULT\|^NO RESULT" dev/release/gpdraw-fix3.log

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
echo "FIX3 FINAL DONE $(date)"
