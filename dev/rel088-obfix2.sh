#!/usr/bin/env bash
# The OpenBLAS warning of test-xbeta-zibb-hurdle-cum.R:454, again: the
# file as at 259949fc (copy in dev/rel088-log/obfix2/testthat/, with the
# helpers) on 0.87.1 and on 0.88.0, and the warning's test alone (the
# file's top-level code, then that test) on 0.88.0, under OpenBLAS
# 0.3.26 with LAPACK and under the reference BLAS.
#   bash dev/rel088-obfix2.sh
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel088
. "$ROOT/dev/rel088-env.sh"
cd "$ROOT" || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
R=C:/Users/adf44/source/r
O=dev/rel088-log/obfix2
T=$ROOT/$O/testthat
bash dev/ciharden-openblas.sh 0.3.26 lapack > $O/build.txt 2>&1; echo "build exit $?"
OB="$ROOT/dev/ciharden-out/Rob0.3.26-lapack/bin/x64/Rscript.exe"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
run_ob() { OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 "$OB" dev/rel088-testcounts.R "$1" frmtmb "$2" > "$3" 2>&1; }
run_ob "$R/rellib-r27" "$T/test-xbeta-base.R" $O/base-r27-ob.txt &
run_ob "$R/rellib-r28" "$T/test-xbeta-base.R" $O/base-r28-ob.txt &
wait
run_ob "$R/rellib-r28" "$T/test-xbeta-block.R" $O/block-r28-ob.txt &
run_ob "$R/rellib-r27" "$T/test-xbeta-block.R" $O/block-r27-ob.txt &
wait
"$RS" dev/rel088-testcounts.R "$R/rellib-r28" frmtmb "$T/test-xbeta-block.R" > $O/block-r28-ref.txt 2>&1
for f in $O/*-ob.txt $O/*-ref.txt; do
  echo "$(basename $f .txt): $(grep '^lib' $f | cut -c1-80) | $(grep 'precise response, with its ends' $f)"
done
rm -rf dev/ciharden-out
echo "OBFIX2 END $(date '+%F %T')"
