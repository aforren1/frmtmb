#!/usr/bin/env bash
# Lane ordinal, fix round 2, last pass: driver 5's test files found the
# cumulative cauchit one-step density 4.3e-9 off the data path at
# |eta| = 1e8 (test-ordinal-tails.R), because it still read the log
# odds. ord_cumulative_osa() now reads the data path's atan2() pieces.
# Reinstalls core, reruns driver 4's 88 files, the density probe, and
# OpenBLAS 0.3.26 and 0.3.32 on 16 files. The gated brms rows do not
# reach the one-step density, so driver 5's run of them stands. Never
# more than two R processes.
#
#   nohup bash dev/ordinal-r87-driver6.sh > dev/ordinal-r87-out/driver6.txt 2>&1 &
#
# The last line of dev/ordinal-r87-out/driver6.txt is "DRIVER6 DONE".
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
O=dev/ordinal-r87-out
F=$O/fx6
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
bash dev/ordinal-r87-par.sh fx6-tests $O/fx4/tests.jobs 2 after
tail -1 $O/fx6-tests.log
grep -E 'RESULT' $O/fx6-tests.log | grep -v 'fail=0 error=0'
grep -E '^\[(failure|error)\]' $O/fx6-tests.log

stamp "probe"
ORD_ARM=after "$RS" dev/ordinal-r87-probe.R > $F/probe-after.txt 2>&1
grep -E '^TOTAL|^MULTI' $F/probe-after.txt

stamp "OpenBLAS"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $F/blas-build-$v.txt 2>&1
  tail -2 $F/blas-build-$v.txt
  RB="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe"
  OPENBLAS_NUM_THREADS=4 bash dev/ordinal-r87-par.sh fx6-blas$v \
    $O/fx/blas.jobs 2 after "$RB"
  tail -1 $O/fx6-blas$v.log
done
rm -rf dev/ciharden-out

stamp "DRIVER6 DONE"
