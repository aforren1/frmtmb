#!/usr/bin/env bash
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
unset OPENBLAS_CORETYPE
R=dev/rel089-flatfix/review
O=$R/out/v4
RR="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
OB=$R/ob/dev/ciharden-out/Rob0.3.32-lapack/bin/x64/Rscript.exe
"$RR" $R/probe15.R C:/Users/adf44/source/r/rellib-r30 > $O/probe15-r30-ref.log 2>&1 &
"$RR" $R/probe15.R C:/Users/adf44/source/r/rellib-r29 > $O/probe15-r29-ref.log 2>&1
wait
$OB $R/probe15.R C:/Users/adf44/source/r/rellib-r30 > $O/probe15-r30-ob32.log 2>&1 &
$OB $R/probe15.R C:/Users/adf44/source/r/rellib-r29 > $O/probe15-r29-ob32.log 2>&1
wait
$OB $R/probe11.R B > $O/probe11-ob32-B.log 2>&1 &
"$RR" $R/probe11.R B > $O/probe11-ref-B.log 2>&1
wait
echo "DRIVER V4D END"
