#!/usr/bin/env bash
# Lane nlpole: test-fit-restart.R and the 24 roundings of
# dev/nlpole-ulp.R under OpenBLAS 0.3.26 and 0.3.32 with LAPACK
# (dev/ciharden-openblas.sh), OPENBLAS_CORETYPE=Haswell, 4 threads; one
# process at a time. Logs dev/nlpole-out/ob-<ver>-*.txt.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true OPENBLAS_NUM_THREADS=4 OPENBLAS_CORETYPE=Haswell
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-nlpole-lib
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-nlpole/dev/stan-cache
export NLPOLE_ARM=after
for v in 0.3.26 0.3.32; do
  OB="dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
  "$OB" dev/nlstop-obrun.R frmtmb tests/testthat/test-fit-restart.R \
    > dev/nlpole-out/ob-$v-fit-restart.txt 2>&1
  "$OB" -e 'cat("blas:", La_library(), "\n")' > dev/nlpole-out/ob-$v-ulp.txt
  "$OB" dev/nlpole-ulp.R >> dev/nlpole-out/ob-$v-ulp.txt 2>&1
done
echo "OB DONE"
