#!/usr/bin/env bash
# Lane startchk: the refused-gap rule's two test files, side by side.
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
export NOT_CRAN=true FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-startchk-lib
O=dev/startchk-out/p13
bash dev/fitcorpus/rscript.sh dev/startchk-run-tests.R frmtmb tests/testthat/test-cert-starts.R > $O/r-test-cert-starts.log 2>&1 &
bash dev/fitcorpus/rscript.sh dev/startchk-run-tests.R frmtmb tests/testthat/test-fit-restart.R > $O/r-test-fit-restart.log 2>&1 &
wait
echo "BATCH r DONE $(date +%T)"
