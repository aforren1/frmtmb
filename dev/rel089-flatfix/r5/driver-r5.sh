#!/usr/bin/env bash
# Review 5 on the tree install (rellib-r30). A: probe19 and the F1 test
# files on the reference BLAS and OpenBLAS 0.3.32 in parallel. B: the
# test files with ordinal mixtures (the only deferred fit-end check), on
# the reference BLAS, two at a time, with a trace that logs each deferred
# run's certificate level before and after.
W=C:/Users/adf44/source/r/frmtmb-wt-rel089
D=$W/dev/rel089-flatfix/r5
O=$D/tree-out
S=C:/Users/adf44/AppData/Local/Temp/2/claude/s/890528857052/scratchpad
cd $W || exit 1
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r30 NOT_CRAN=true
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
unset OPENBLAS_CORETYPE
REF="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
OB=$W/dev/rel089-flatfix/review/ob/dev/ciharden-out/Rob0.3.32-lapack/bin/x64/Rscript.exe
echo "R5 DRIVER START $(date +%T)"
export PROBE_LIB=C:/Users/adf44/source/r/rellib-r30
"$REF" $D/probe19-scratch.R > $O/probe19-ref.log 2>&1 &
"$OB" $D/probe19-scratch.R > $O/probe19-ob32.log 2>&1
wait
unset PROBE_LIB
echo "probe19 done $(date +%T)"
for b in test-cert-flat test-cert test-se-check test-ordinal-mixture test-ordinal-mixture-brms test-mixture-refcat-na test-mixture-reference test-mixture-start test-mixture-starts test-mixture-weight-se test-bcm-latent-mixtures test-prior-mixture-theta test-compat; do
  "$REF" $W/dev/ciharden-run1.R base frmtmb tests/testthat/$b.R > $O/$b-ref.txt 2>&1 &
  "$OB" $W/dev/ciharden-run1.R base frmtmb tests/testthat/$b.R > $O/$b-ob32.txt 2>&1
  wait
  echo "$b ref: $(grep -a '^RESULT' $O/$b-ref.txt) | ob32: $(grep -a '^RESULT' $O/$b-ob32.txt)"
done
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
echo "R5 DRIVER END $(date +%T)"
