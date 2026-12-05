#!/usr/bin/env bash
# Lane ordinal, fix round 2: after cauchit's ordinal densities moved to
# atan2() (R/links.R, R/families.R, R/thres.R) and one new test in
# test-numerical-robustness.R. Reinstalls core, reruns driver 4's 88
# files (the ordinal, link, numeric and simplex files, and every core
# file that names the probit), the density probe, the gated tests that
# fit cauchit, each by its description, and OpenBLAS 0.3.26 and 0.3.32
# on 16 files. Never more than two R processes.
#
#   nohup bash dev/ordinal-r87-driver5.sh > dev/ordinal-r87-out/driver5.txt 2>&1 &
#
# The last line of dev/ordinal-r87-out/driver5.txt is "DRIVER5 DONE".
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
O=dev/ordinal-r87-out
F=$O/fx5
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

stamp "test files"
bash dev/ordinal-r87-par.sh fx5-tests $O/fx4/tests.jobs 2 after
tail -1 $O/fx5-tests.log

stamp "probe and gated cauchit tests"
ORD_ARM=after "$RS" dev/ordinal-r87-probe.R > $F/probe-after.txt 2>&1 &
"$RS" dev/ordinal-r87-fx2-gated.R > $F/gated.txt 2>&1 &
wait
grep -E '^TOTAL|^MULTI' $F/probe-after.txt
grep -E '^GATED|^  \[' $F/gated.txt

stamp "OpenBLAS"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $F/blas-build-$v.txt 2>&1
  tail -2 $F/blas-build-$v.txt
  RB="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe"
  OPENBLAS_NUM_THREADS=4 bash dev/ordinal-r87-par.sh fx5-blas$v \
    $O/fx/blas.jobs 2 after "$RB"
  tail -1 $O/fx5-blas$v.log
done
rm -rf dev/ciharden-out

stamp "DRIVER5 DONE"
