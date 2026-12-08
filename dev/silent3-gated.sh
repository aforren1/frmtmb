#!/usr/bin/env bash
# The gated brms tier on the seven files that can reach this lane's
# changes, lane build, two R processes at a time. Ends with "GATED DONE".
cd "$(dirname "$0")/.." || exit 1
export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-silent3-lib;C:/Users/adf44/source/r/rellib-r27"
bash dev/silent3-par.sh gated dev/silent3-jobs-gated.txt 2
echo "GATED DONE $(date +%T)"
