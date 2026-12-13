#!/usr/bin/env bash
# review of the defect fixes: probe11 on the reference BLAS and OpenBLAS 0.3.32
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
unset OPENBLAS_CORETYPE
R=dev/rel089-flatfix/review
O=$R/out/v4
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" $R/probe11.R ${1:-A,B,C,D} > $O/probe11-ref.log 2>&1 &
$R/ob/dev/ciharden-out/Rob0.3.32-lapack/bin/x64/Rscript.exe $R/probe11.R ${2:-B,C} > $O/probe11-ob32.log 2>&1
wait
echo "DRIVER V4 END"
