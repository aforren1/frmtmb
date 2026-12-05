#!/usr/bin/env bash
# Lane ordinal, round of 2026-12-03: the second long run, never more
# than two R processes at once.
#
#   nohup bash dev/ordinal-r87-driver2.sh > dev/ordinal-r87-out/driver2.txt 2>&1 &
#
# 1. brms-15 under brms 2.23.0 and 2.24.0 (the first run's script could
#    not see frmtmb's internals); test-nonfinite-gradient.R after its fix;
#    test-drmtmb-agreement.R with its own gate;
# 2. the changed numeric tests under OpenBLAS 0.3.26 and 0.3.32, LAPACK
#    routed to OpenBLAS;
# 3. every suite in one session, three ways;
# 4. R CMD check --as-cran of core.
# The last line of dev/ordinal-r87-out/driver2.txt is "DRIVER2 DONE".
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
O=dev/ordinal-r87-out
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export NOT_CRAN=true
: "${TMP:?TMP is unset}"
stamp() { echo "$(date +%H:%M:%S) $*"; }

stamp "phase 1: brms-15, the fixed test, drmTMB agreement"
"$RS" dev/ordinal-r87-brms15.R brms223 > $O/brms15-223.txt 2>&1 &
"$RS" dev/ordinal-r87-brms15.R brms224 > $O/brms15-224.txt 2>&1 &
wait
grep -h -E '^BRMS15|^Error' $O/brms15-*.txt
printf 'frmtmb tests/testthat/test-nonfinite-gradient.R\n' > $O/fix.jobs
bash dev/ordinal-r87-par.sh fix $O/fix.jobs 2 after
printf 'frmtmb tests/testthat/test-drmtmb-agreement.R\n' > $O/drm.jobs
FRMTMB_DRMTMB_FIT_TESTS=true bash dev/ordinal-r87-par.sh drm $O/drm.jobs 2 after
cat $O/fix.log $O/drm.log

stamp "phase 2: OpenBLAS"
: > $O/blas.jobs
for f in test-ordinal-tails test-softmax-tails test-numerical-robustness \
         test-ordinal test-ordinal-disc-thres test-ordinal-mixture \
         test-nonfinite-gradient test-thres test-dirichlet-multinomial \
         test-simplex-families test-optima test-cumulative-cs \
         test-hurdle-cum-thres-cs test-osa-cdf; do
  echo "frmtmb tests/testthat/$f.R" >> $O/blas.jobs
done
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $O/blas-build-$v.txt 2>&1
  tail -2 $O/blas-build-$v.txt
  RB="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe"
  OPENBLAS_NUM_THREADS=4 bash dev/ordinal-r87-par.sh blas$v $O/blas.jobs 2 \
    after "$RB"
done

stamp "phase 3: sessions"
bash dev/ordinal-r87-sessions.sh r87sess 2

stamp "phase 4: R CMD check"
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

stamp "DRIVER2 DONE"
