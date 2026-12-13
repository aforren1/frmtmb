#!/usr/bin/env bash
# Lane flat (round R1): the flat test under OpenBLAS with LAPACK
# (dev/ciharden-openblas.sh <ver> lapack, 0.3.26 and 0.3.32), on the
# draws nearest the threshold in the reference-BLAS run
# (dev/flat-join.log, "Nearest the threshold"), and the test file.
# One R process at a time. Writes dev/flat-out/ob<ver>/<id>.tsv (by
# dev/flat-accept.R) and dev/flat-out/ob<ver>-test.log; final line
# "OPENBLAS DONE".
#   bash dev/flat-openblas.sh > dev/flat-out/openblas-driver.log 2>&1
cd /c/Users/adf44/source/r/frmtmb-wt-flat || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export OPENBLAS_NUM_THREADS=4
for ver in 0.3.26 0.3.32; do
  echo "== build $ver"
  bash dev/ciharden-openblas.sh "$ver" lapack 2>&1 | tail -15
  R="dev/ciharden-out/Rob$ver-lapack/bin/x64/Rscript.exe"
  [ -x "$R" ] || { echo "no $R"; continue; }
  # case:draws
  for cd in d-nl-ridge-weakprior:20 n-skewn-three-bodies:5 \
            d-alias-ri-reml:20 d-gp-hbypois:5 d-gp-hsgp-sigz:5 \
            d-nl-pole-ownside:5 c-ext-surv-rp-bc-df3:5 c-ext-eam-lba3:5 \
            d-nl-cumpow-s22:5 c-poi-rs-a:5; do
    id=${cd%%:*}; nd=${cd##*:}
    t0=$(date +%s)
    "$R" dev/flat-accept.R "$id" "$nd" "dev/flat-out/ob$ver" \
      > "dev/flat-out/ob$ver-$id.log" 2>&1
    echo "$ver $id rc=$? $(( $(date +%s) - t0 ))s"
  done
  NOT_CRAN=true "$R" dev/flat-test1.R > "dev/flat-out/ob$ver-test.log" 2>&1
  echo "$ver test rc=$? $(tail -3 dev/flat-out/ob$ver-test.log | tr '\n' ' ')"
done
echo "OPENBLAS DONE"
