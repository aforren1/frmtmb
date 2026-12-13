#!/usr/bin/env bash
# tier findings: item 1 probe on the reference BLAS and item 2 probe on
# OpenBLAS 0.3.32 (LAPACK, 4 threads, CORETYPE unset), then item 2 on the
# reference BLAS; at most 2 R processes
. C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/rel089-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export NOT_CRAN=true TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
D=dev/rel089-flatfix
REF="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
OB=dev/ciharden-out/Rob0.3.32-lapack/bin/x64/Rscript.exe
"$REF" $D/tier-probe2.R > $D/tier-probe2.log 2>&1 &
( unset OPENBLAS_CORETYPE; export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
  "$OB" $D/ob-probe.R > $D/ob-probe-ob32.log 2>&1 )
wait
"$REF" $D/ob-probe.R > $D/ob-probe-ref.log 2>&1
echo "DRIVER8 END"
