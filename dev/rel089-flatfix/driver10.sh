#!/usr/bin/env bash
# defect decisions: install core, the three fits on both BLAS, then
# test-cert-flat.R and the six affected files on both BLAS, 2 at a time
. C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/rel089-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
D=dev/rel089-flatfix
bash dev/rel089-install.sh C:/Users/adf44/source/r/rellib-r30 core
( export NOT_CRAN=true OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
  "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" $D/defect-vcov.R > $D/defect-vcov-after2-ref.log 2>&1 &
  dev/ciharden-out/Rob0.3.32-lapack/bin/x64/Rscript.exe $D/defect-vcov.R > $D/defect-vcov-after2-ob32.log 2>&1
  wait )
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r30
unset OPENBLAS_CORETYPE
for c in "flatfix-seven-ref ref" "flatfix-seven-ob32 ob0.3.32-lapack-t4"; do
  set -- $c
  bash dev/ciharden-scan.sh $1 $2 base 2 $D/seven.jobs
  cat dev/ciharden-log/$1.sum
  grep -h DETAIL dev/ciharden-log/$1-suite/*.txt | cut -c1-300
done
echo "DRIVER10 END"
