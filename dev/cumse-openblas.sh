#!/usr/bin/env bash
# Lane cumse: the changed test files and the 4915 reference under the R
# copies whose BLAS and LAPACK are OpenBLAS (dev/ciharden-openblas.sh),
# two R processes at a time, 4 OpenBLAS threads as on the runners.
#   bash dev/cumse-openblas.sh
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-cumse
cd "$WT"
export NOT_CRAN=true FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-cumse-lib
export OPENBLAS_NUM_THREADS=4
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
OUT=dev/cumse-out/openblas
mkdir -p "$OUT"
jobs_list=()
for v in 0.3.26 0.3.32; do
  for f in test-se-reparam-reml test-se-check test-se-conv \
           test-se-exact-hessian test-se-flags test-se-limit \
           test-se-lost-re-predict test-se-reparam-inv test-se-reparam \
           test-se-tier test-ordinal-fitted test-predict-lp-basis; do
    jobs_list+=("$v test $f")
  done
  jobs_list+=("$v ref s30-2")
done
for j in "${jobs_list[@]}"; do
  set -- $j
  RS="$WT/dev/ciharden-out/Rob$1-lapack/bin/x64/Rscript.exe"
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
  if [ "$2" = test ]; then
    ( "$RS" dev/release/run-tests.R frmtmb "tests/testthat/$3.R" \
        > "$OUT/$1-$3.txt" 2>&1 ) &
  else
    ( "$RS" dev/cumse-ref-cum.R s30 2 lane > "$OUT/$1-ref-s30-2.txt" 2>&1 ) &
  fi
done
wait
grep -H "^RESULT\|^DETAIL FAIL\|^DETAIL ERROR" "$OUT"/*.txt
grep -H "Est.Error: max" "$OUT"/*-ref-*.txt
