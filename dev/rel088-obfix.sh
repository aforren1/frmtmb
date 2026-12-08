#!/usr/bin/env bash
# After the chain: the one warning the OpenBLAS phase saw
# (test-xbeta-zibb-hurdle-cum.R:454, "xbeta fits a precise response, with
# its ends", in all four configurations) run under OpenBLAS 0.3.26 with
# LAPACK on the release build, on 0.87.1 and on each lane's own build, to
# find the lane that brings it; and test-fit-restart.R's per-test counts
# under the reference BLAS and OpenBLAS (326 against 325 expectations).
# Two R processes at most; the R copy is built first and deleted after.
#   bash dev/rel088-obfix.sh
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel088
. "$ROOT/dev/rel088-env.sh"
cd "$ROOT" || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$ROOT/dev/stan-cache
R=C:/Users/adf44/source/r
O=dev/rel088-log/obfix
mkdir -p $O
bash dev/ciharden-openblas.sh 0.3.26 lapack > $O/build.txt 2>&1; echo "build exit $?"
OB="$ROOT/dev/ciharden-out/Rob0.3.26-lapack/bin/x64/Rscript.exe"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
X=$ROOT/tests/testthat/test-xbeta-zibb-hurdle-cum.R
F=$ROOT/tests/testthat/test-fit-restart.R
run_ob() { OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 "$OB" dev/rel088-testcounts.R "$1" frmtmb "$2" > "$3" 2>&1; }
run_ob "$R/rellib-r28" "$X" $O/xbeta-r28.txt &
run_ob "$R/rellib-r27" "$X" $O/xbeta-r27.txt &
wait
for l in aldglobal2 compoisk gpdraw gpjoint nlpole2 parity4 port224 seremeas silent3 slopes2; do
  run_ob "$R/wt-$l-lib;$R/rellib-r27" "$X" $O/xbeta-$l.txt &
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
done
wait
run_ob "$R/rellib-r28" "$F" $O/restart-ob26.txt &
"$RS" dev/rel088-testcounts.R "$R/rellib-r28" frmtmb "$F" > $O/restart-ref.txt 2>&1 &
wait
for f in $O/xbeta-*.txt; do
  echo "$(basename $f .txt): $(grep -c . $f) lines; $(grep 'precise response, with its ends' $f)"
done
diff <(grep '^TEST' $O/restart-ref.txt) <(grep '^TEST' $O/restart-ob26.txt)
rm -rf dev/ciharden-out
echo "OBFIX END $(date '+%F %T')"
