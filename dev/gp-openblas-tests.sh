#!/usr/bin/env bash
# Lane gp: test files under the OpenBLAS (LAPACK too) copy of R, one process
# per file. Usage: bash dev/gp-openblas-tests.sh <ver> <outdir> <file...>
WT=C:/Users/adf44/source/r/frmtmb-wt-gp
cd $WT
ver=$1; out=$2; shift 2
RS=$WT/dev/ciharden-out/Rob$ver-lapack/bin/x64/Rscript.exe
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$WT/dev/stan-cache NOT_CRAN=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-gp-lib OPENBLAS_NUM_THREADS=4
mkdir -p $out
for f in "$@"; do
  "$RS" dev/release/run-tests.R frmtmb $f > $out/$(basename $f .R).txt 2>&1
  echo "$(grep -a '^RESULT' $out/$(basename $f .R).txt | tail -1)" >> $out/summary.txt
done
echo DONE >> $out/summary.txt
