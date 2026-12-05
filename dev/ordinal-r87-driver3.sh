#!/usr/bin/env bash
# Lane ordinal, fix round 1: every rerun the fixes need, never more than
# two R processes at once (the timing phase runs one at a time).
#
#   nohup bash dev/ordinal-r87-driver3.sh > dev/ordinal-r87-out/driver3.txt 2>&1 &
#
# 1. timings, base and lane interleaved, two runs each: the review's
#    ordinal-rv-probit2.R, ordinal-rv-probit.R and ordinal-rv-perf.R,
#    and dev/ordinal-r87-fx-prof3.R;
# 2. the review's value checks on the fixed build: cmp (against its
#    base record), cll, dm, switch, osa;
# 3. the ordinal, link, numeric and simplex test files, and frmtmb.sample's
#    ordinal files, one per process; the base build on the new tests;
# 4. the gated tests this lane touched, by description;
# 5. OpenBLAS 0.3.26 and 0.3.32 (LAPACK too) on 16 files, and the
#    ulp-moved mixture counts the two test comments quote;
# 6. R CMD check --as-cran of core.
# The last line of dev/ordinal-r87-out/driver3.txt is "DRIVER3 DONE".
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
O=dev/ordinal-r87-out
F=$O/fx
mkdir -p $F
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export NOT_CRAN=true
: "${TMP:?TMP is unset}"
stamp() { echo "$(date +%H:%M:%S) $*"; }

stamp "phase 1: timings, one R at a time"
for s in probit2 probit perf; do
  for a in base lane lane base; do
    n=$(ls $F/time-$s-$a-*.txt 2>/dev/null | wc -l)
    RV_ARM=$a "$RS" dev/reviews/ordinal-rv-$s.R > $F/time-$s-$a-$((n + 1)).txt 2>&1
  done
done
for a in before after after before; do
  n=$(ls $F/time-prof3-$a-*.txt 2>/dev/null | wc -l)
  "$RS" dev/ordinal-r87-fx-prof3.R $a > $F/time-prof3-$a-$((n + 1)).txt 2>&1
done
grep -h -E '^arm|^FIT|^TAPE|^PERF|^PROF3' $F/time-*.txt

stamp "phase 2: the review's value checks"
RV_ARM=lane "$RS" dev/ordinal-r87-fx-rv-cmp.R > $F/rv-cmp-lane.txt 2>&1 &
RV_ARM=lane "$RS" dev/reviews/ordinal-rv-cll.R > $F/rv-cll-lane.txt 2>&1 &
wait
"$RS" dev/ordinal-r87-fx-rv-cmp2.R > $F/rv-cmp2.txt 2>&1 &
RV_ARM=lane "$RS" dev/reviews/ordinal-rv-dm.R > $F/rv-dm-lane.txt 2>&1 &
wait
RV_ARM=lane "$RS" dev/reviews/ordinal-rv-switch.R > $F/rv-switch-lane.txt 2>&1 &
RV_ARM=lane "$RS" dev/reviews/ordinal-rv-osa.R > $F/rv-osa-lane.txt 2>&1 &
wait
tail -3 $F/rv-cmp2.txt

stamp "phase 3: test files"
: > $F/tests.jobs
for f in $(ls tests/testthat/test-*.R | grep -E 'ordinal|hurdle-cum|cumulative|thres|multinomial|dirichlet|categ|simplex|optima|numerical-robust|dpar-eta|osa|softmax|refcat|links|probit|cloglog|nl-family|nonfinite-gradient'); do
  echo "frmtmb $f" >> $F/tests.jobs
done
for f in $(grep -l -E 'cumulative|sratio|cratio|acat\(|categorical|multinomial|dirichlet' extensions/frmtmb.sample/tests/testthat/test-*.R); do
  echo "frmtmb.sample $f" >> $F/tests.jobs
done
bash dev/ordinal-r87-par.sh fx-tests $F/tests.jobs 2 after
printf 'frmtmb tests/testthat/test-ordinal-tails.R\nfrmtmb tests/testthat/test-softmax-tails.R\nfrmtmb tests/testthat/test-numerical-robustness.R\n' > $F/base.jobs
bash dev/ordinal-r87-par.sh fx-base $F/base.jobs 2 before

stamp "phase 4: gated tests, by description"
"$RS" dev/ordinal-r87-fx-gated.R > $F/gated.txt 2>&1
grep -E '^GATED|^  \[' $F/gated.txt

stamp "phase 5: OpenBLAS"
: > $F/blas.jobs
for f in test-ordinal-tails test-softmax-tails test-numerical-robustness \
         test-ordinal test-ordinal-disc-thres test-ordinal-mixture \
         test-nonfinite-gradient test-thres test-dirichlet-multinomial \
         test-simplex-families test-optima test-cumulative-cs \
         test-hurdle-cum-thres-cs test-osa-cdf test-multinomial \
         test-ordinal-tie; do
  echo "frmtmb tests/testthat/$f.R" >> $F/blas.jobs
done
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $F/blas-build-$v.txt 2>&1
  tail -2 $F/blas-build-$v.txt
  RB="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe"
  OPENBLAS_NUM_THREADS=4 bash dev/ordinal-r87-par.sh fx-blas$v $F/blas.jobs 2 \
    after "$RB"
done
RB="$ROOT/dev/ciharden-out/Rob0.3.26-lapack/bin/Rscript.exe"
OPENBLAS_NUM_THREADS=4 "$RB" dev/ordinal-r87-omx.R before > $F/omx-before-ob26.txt 2>&1 &
OPENBLAS_NUM_THREADS=4 "$RB" dev/ordinal-r87-omx.R after > $F/omx-after-ob26.txt 2>&1 &
wait
"$RS" dev/ordinal-r87-mix3.R before > $F/mix3-before.txt 2>&1 &
"$RS" dev/ordinal-r87-mix3.R after > $F/mix3-after.txt 2>&1 &
wait
for a in before after; do
  echo "OMX $a se warnings: $(grep -c 'se=1' $F/omx-$a-ob26.txt) of $(grep -c '^OMX' $F/omx-$a-ob26.txt)"
done
grep -h '^MIX3' $F/mix3-*.txt
rm -rf dev/ciharden-out

stamp "phase 6: R CMD check"
CK="$ROOT/dev/ordinal-check/core"
rm -rf "$CK"; mkdir -p "$CK"
(
  cd "$CK"
  export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
  export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
  export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
  export R_LIBS="C:/Users/adf44/source/r/wt-ordinal-lib;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25;C:/Users/adf44/AppData/Local/R/win-library/4.6"
  unset NOT_CRAN
  R="/c/Program Files/R/R-4.6.1/bin/R.exe"
  "$R" CMD build "$(cygpath -w "$ROOT")" > build.log 2>&1
  tar=$(ls -t frmtmb_*.tar.gz | head -1)
  "$R" CMD check --as-cran "$tar" > check.log 2>&1
)
grep -a -E '^Status|^\* checking .*(ERROR|WARNING|NOTE)' "$CK/check.log"
grep -a -E '^── (Failure|Error)|^\[ FAIL' "$CK"/frmtmb.Rcheck/tests/testthat.Rout* 2>/dev/null

stamp "DRIVER3 DONE"
