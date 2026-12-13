#!/usr/bin/env bash
# Review 5, part B of driver-r5.sh again: the first trace read the level
# with fit_cert(), which calls sdr_of(), which runs a pending deferred
# check itself (defer-perturbed.log). This trace reads it from the
# records alone, and the cert_signal() trace logs each ord_degenerate
# record. Reference BLAS, two files at a time.
W=C:/Users/adf44/source/r/frmtmb-wt-rel089
D=$W/dev/rel089-flatfix/r5
O=$D/tree-out
S=C:/Users/adf44/AppData/Local/Temp/2/claude/s/890528857052/scratchpad
cd $W || exit 1
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r30 NOT_CRAN=true
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
unset OPENBLAS_CORETYPE PROBE_LIB
REF="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
echo "R5B DRIVER START $(date +%T)"
export DEFER_LOG=$O/defer.log
: > $DEFER_LOG
set -- frmtmb:tests/testthat/test-brms-layout.R frmtmb:tests/testthat/test-brms-postfit.R \
  frmtmb:tests/testthat/test-cert-flat.R frmtmb:tests/testthat/test-compat.R \
  frmtmb:tests/testthat/test-cumulative-cs.R frmtmb:tests/testthat/test-family-fitend.R \
  frmtmb:tests/testthat/test-linpred-layers.R frmtmb:tests/testthat/test-mixture-refcat-na.R \
  frmtmb:tests/testthat/test-mixture-starts.R frmtmb:tests/testthat/test-nonfinite-gradient.R \
  frmtmb:tests/testthat/test-optima.R frmtmb:tests/testthat/test-ordinal-mixture-brms.R \
  frmtmb:tests/testthat/test-ordinal-mixture.R frmtmb:tests/testthat/test-ordinal-thres-names.R \
  frmtmb:tests/testthat/test-predict-draw-edge.R frmtmb:tests/testthat/test-prior-mixture-theta.R \
  frmtmb.sample:extensions/frmtmb.sample/tests/testthat/test-ordinal-mixture-draws.R
while [ $# -gt 0 ]; do
  p1=${1%%:*}; f1=${1#*:}; b1=$(basename $f1 .R); shift
  "$REF" $S/run1-trace.R base $p1 $f1 > $O/$b1-trace-ref.txt 2>&1 &
  if [ $# -gt 0 ]; then
    p2=${1%%:*}; f2=${1#*:}; b2=$(basename $f2 .R); shift
    "$REF" $S/run1-trace.R base $p2 $f2 > $O/$b2-trace-ref.txt 2>&1
    echo "$b2 trace: $(grep -a '^RESULT' $O/$b2-trace-ref.txt)"
  fi
  wait
  echo "$b1 trace: $(grep -a '^RESULT' $O/$b1-trace-ref.txt)"
done
echo "deferred runs: $(wc -l < $DEFER_LOG)"
echo "R5B DRIVER END $(date +%T)"
