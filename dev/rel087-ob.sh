#!/usr/bin/env bash
# OpenBLAS with LAPACK on the merged build, as the ubuntu runners round:
# 0.3.26 and 0.3.32, each with OPENBLAS_CORETYPE=Haswell and unset, on
# the files of dev/rel087-log/ob.jobs (the brief's list and the files each
# lane names under OpenBLAS). 4 threads, OB_N files at once (2 by
# default); every gate on; brms 2.24.0 from uplib-r87. The R copies are
# built first, alone, and deleted after. Adapted from dev/rel086-ob.sh.
#   bash dev/rel087-ob.sh
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel087 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r26
UP=C:/Users/adf44/source/r/uplib-r87
L=dev/rel087-log
bash dev/ciharden-openblas.sh 0.3.26 lapack > $L/ob26-build.txt 2>&1; echo "build 0.3.26 exit $?"
bash dev/ciharden-openblas.sh 0.3.32 lapack > $L/ob32-build.txt 2>&1; echo "build 0.3.32 exit $?"
for v in 26 32; do
  unset OPENBLAS_CORETYPE
  bash dev/ciharden-scan.sh r087-ob$v ob0.3.$v-lapack-t4 "$UP" ${OB_N:-2} $L/ob.jobs
  OPENBLAS_CORETYPE=Haswell bash dev/ciharden-scan.sh r087-ob$v-hsw ob0.3.$v-lapack-t4 "$UP" ${OB_N:-2} $L/ob.jobs
done
for r in ob26 ob26-hsw ob32 ob32-hsw; do
  echo "== $r"; tail -1 dev/ciharden-log/r087-$r.sum
  grep -h '^blas:' dev/ciharden-log/r087-$r-suite/*.txt | sed 's/gemm600=.*//' | sort | uniq -c | head -3
  grep -h '^lib:' dev/ciharden-log/r087-$r-suite/*.txt | awk '{print $NF}' | sort | uniq -c
  grep -h '^upstream: brms' dev/ciharden-log/r087-$r-suite/*.txt | sort | uniq -c
done
rm -rf dev/ciharden-out
echo "OB END"
