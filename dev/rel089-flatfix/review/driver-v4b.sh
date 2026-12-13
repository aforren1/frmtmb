#!/usr/bin/env bash
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
unset OPENBLAS_CORETYPE
R=dev/rel089-flatfix/review
O=$R/out/v4
$R/ob/dev/ciharden-out/Rob0.3.32-lapack/bin/x64/Rscript.exe $R/probe12.R > $O/probe12-ob32.log 2>&1 &
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" $R/probe11.R C,D > $O/probe11-ref-CD.log 2>&1
wait
$R/ob/dev/ciharden-out/Rob0.3.32-lapack/bin/x64/Rscript.exe $R/probe11.R C > $O/probe11-ob32-C.log 2>&1 &
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" $R/probe12.R > $O/probe12-ref.log 2>&1
wait
echo "DRIVER V4B END"
