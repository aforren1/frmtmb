#!/usr/bin/env bash
# tier findings: the six affected files, every gate on, on the reference
# BLAS and on OpenBLAS 0.3.32 (LAPACK, 4 threads, CORETYPE unset), 2 at a time
. C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/rel089-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r30
unset OPENBLAS_CORETYPE
for c in "flatfix-six-ref ref" "flatfix-six-ob32 ob0.3.32-lapack-t4"; do
  set -- $c
  bash dev/ciharden-scan.sh $1 $2 base 2 dev/rel089-flatfix/six.jobs
  cat dev/ciharden-log/$1.sum
  grep -h DETAIL dev/ciharden-log/$1-suite/*.txt | cut -c1-300
done
echo "DRIVER9 END"
