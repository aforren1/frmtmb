#!/usr/bin/env bash
# scratch tests: tst.sh <tag> <test files (basenames)...>; ref and OpenBLAS 0.3.32 in parallel
S=C:/Users/adf44/AppData/Local/Temp/2/claude/s/890528857052/scratchpad
W=C:/Users/adf44/source/r/frmtmb-wt-rel089
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r30 NOT_CRAN=true
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
unset OPENBLAS_CORETYPE
REF="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
OB=$W/dev/rel089-flatfix/review/ob/dev/ciharden-out/Rob0.3.32-lapack/bin/x64/Rscript.exe
tag=$1; shift
for f in "$@"; do
  b=$(basename "$f" .R)
  "$REF" $W/dev/ciharden-run1.R "$S/lib" frmtmb "$S/pkg/tests/testthat/$b.R" > $S/out/$tag-$b-ref.txt 2>&1 &
  "$OB" $W/dev/ciharden-run1.R "$S/lib" frmtmb "$S/pkg/tests/testthat/$b.R" > $S/out/$tag-$b-ob32.txt 2>&1
  wait
  echo "$b ref: $(grep -a '^RESULT' $S/out/$tag-$b-ref.txt) | ob32: $(grep -a '^RESULT' $S/out/$tag-$b-ob32.txt)"
done
echo "TST $tag END"
