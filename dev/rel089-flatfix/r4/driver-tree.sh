#!/usr/bin/env bash
# Review 4 on the tree install (rellib-r30): the 118 test files of the
# scratch scan (list1.txt) and the reviewer's probes 11d and 12 to 16,
# each on the reference BLAS and OpenBLAS 0.3.32 in parallel (2 R
# processes at most).
W=C:/Users/adf44/source/r/frmtmb-wt-rel089
D=$W/dev/rel089-flatfix/r4
O=$D/tree-out
cd $W || exit 1
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r30 NOT_CRAN=true
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
unset OPENBLAS_CORETYPE PROBE_LIB
REF="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
OB=$W/dev/rel089-flatfix/review/ob/dev/ciharden-out/Rob0.3.32-lapack/bin/x64/Rscript.exe
echo "TREE DRIVER START $(date +%T)"
for p in 11d 12 13 14 15 16 pm c m4; do
  a=""; [ "$p" = 15 ] && a=C:/Users/adf44/source/r/rellib-r30
  "$REF" $D/probes/probe$p.R $a > $O/probe$p-ref.log 2>&1 &
  "$OB" $D/probes/probe$p.R $a > $O/probe$p-ob32.log 2>&1
  wait
  echo "probe$p done $(date +%T)"
done
while read -r b; do
  [ -n "$b" ] || continue
  "$REF" $W/dev/ciharden-run1.R base frmtmb tests/testthat/$b.R > $O/$b-ref.txt 2>&1 &
  "$OB" $W/dev/ciharden-run1.R base frmtmb tests/testthat/$b.R > $O/$b-ob32.txt 2>&1
  wait
  echo "$b ref: $(grep -a '^RESULT' $O/$b-ref.txt) | ob32: $(grep -a '^RESULT' $O/$b-ob32.txt)"
done < $D/list1.txt
echo "TREE DRIVER END $(date +%T)"
