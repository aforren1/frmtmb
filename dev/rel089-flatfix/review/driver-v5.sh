#!/usr/bin/env bash
# review 4 recheck: probes 11 to 18 on the tree install, two lanes
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
unset OPENBLAS_CORETYPE
R=dev/rel089-flatfix/review
O=$R/out/v5
RR="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
OB=$R/ob/dev/ciharden-out/Rob0.3.32-lapack/bin/x64/Rscript.exe
T=tests/testthat
L1="$T/test-ordinal.R $T/test-ordinal-disc-thres.R $T/test-ordinal-fitted.R $T/test-ordinal-tails.R $T/test-ordinal-thres-names.R $T/test-ordinal-tie.R $T/test-thres.R $T/test-thres-refit.R $T/test-sratio-thresholds.R $T/test-cs-factor.R $T/test-cs-bar-brms.R $T/test-cumulative-cs.R $T/test-hurdle-cum-thres-cs.R"
L2="$T/test-brms-shapes.R $T/test-brms-shapes-punch.R $T/test-brms-shapes-punch2.R $T/test-brms-priors.R $T/test-prior-compat.R $T/test-ordinal-mixture.R $T/test-ordinal-mixture-brms.R $T/test-mixture-starts.R $T/test-family-fitend.R $T/test-nonfinite-gradient.R $T/test-xbeta-zibb-hurdle-cum.R $T/test-brms-likelihood.R $T/test-emmeans.R"
(
  for p in 18; do :; done
  "$RR" $R/probe18.R C:/Users/adf44/source/r/rellib-r30 now > $O/probe18-r30-ref.log 2>&1
  "$RR" $R/probe11.R A,B,C,D > $O/probe11-ref.log 2>&1
  for p in 12 13 14 16; do "$RR" $R/probe$p.R > $O/probe$p-ref.log 2>&1; done
  "$RR" $R/probe15.R C:/Users/adf44/source/r/rellib-r30 > $O/probe15-ref.log 2>&1
  "$RR" $R/probe17.R $O/probe17-L1-ref.log $L1 > $O/probe17-L1-ref.out 2>&1
) &
(
  $OB $R/probe18.R C:/Users/adf44/source/r/rellib-r30 now > $O/probe18-r30-ob32.log 2>&1
  $OB $R/probe18.R C:/Users/adf44/source/r/rellib-r30 before > $O/probe18-r30before-ob32.log 2>&1
  $OB $R/probe18.R C:/Users/adf44/source/r/rellib-r29 now > $O/probe18-r29-ob32.log 2>&1
  $OB $R/probe11.R B,C > $O/probe11-ob32.log 2>&1
  for p in 12 13 14 16; do $OB $R/probe$p.R > $O/probe$p-ob32.log 2>&1; done
  $OB $R/probe15.R C:/Users/adf44/source/r/rellib-r30 > $O/probe15-ob32.log 2>&1
  "$RR" $R/probe17.R $O/probe17-L2-ref.log $L2 > $O/probe17-L2-ref.out 2>&1
) 
wait
echo "DRIVER V5 END"
