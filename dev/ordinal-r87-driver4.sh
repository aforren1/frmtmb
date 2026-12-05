#!/usr/bin/env bash
# Lane ordinal, fix round 1, last pass: after probit's tail term moved
# to ord_logit_eta and its derivative at exactly |eta| = 1000 (R/links.R),
# and one test comment. The review's bernoulli timings again, interleaved. Reinstall core,
# rerun the files the change reaches (the ordinal, link, numeric and
# simplex files of driver 3 and every core file that names the probit),
# the review's switch check, OpenBLAS 0.3.26 and 0.3.32 on 16 files, and
# R CMD check --as-cran of core. Never more than two R processes.
#
#   nohup bash dev/ordinal-r87-driver4.sh > dev/ordinal-r87-out/driver4.txt 2>&1 &
#
# The last line of dev/ordinal-r87-out/driver4.txt is "DRIVER4 DONE".
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
O=dev/ordinal-r87-out
F=$O/fx4
mkdir -p $F
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export NOT_CRAN=true
: "${TMP:?TMP is unset}"
stamp() { echo "$(date +%H:%M:%S) $*"; }

stamp "install"
"/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL \
  --library=C:/Users/adf44/source/r/wt-ordinal-lib --no-multiarch . \
  > $F/install.txt 2>&1
tail -1 $F/install.txt

stamp "timings, base and lane interleaved, one R at a time"
for s in probit2 probit; do
  for a in base lane lane base; do
    n=$(ls $F/time-$s-$a-*.txt 2>/dev/null | wc -l)
    RV_ARM=$a "$RS" dev/reviews/ordinal-rv-$s.R > $F/time-$s-$a-$((n + 1)).txt 2>&1
  done
done
grep -h -E "^arm|^FIT|^TAPE" $F/time-*.txt

stamp "test files"
{
  cat $O/fx/tests.jobs
  for f in $(ls tests/testthat/test-*.R | xargs grep -l 'probit'); do
    echo "frmtmb $f"
  done
} | sort -u > $F/tests.jobs
bash dev/ordinal-r87-par.sh fx4-tests $F/tests.jobs 2 after
RV_ARM=lane "$RS" dev/reviews/ordinal-rv-switch.R > $F/rv-switch-lane.txt 2>&1
grep -E '^probit' $F/rv-switch-lane.txt

stamp "OpenBLAS"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $F/blas-build-$v.txt 2>&1
  tail -2 $F/blas-build-$v.txt
  RB="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe"
  OPENBLAS_NUM_THREADS=4 bash dev/ordinal-r87-par.sh fx4-blas$v \
    $O/fx/blas.jobs 2 after "$RB"
done
rm -rf dev/ciharden-out

stamp "R CMD check"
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

stamp "DRIVER4 DONE"
