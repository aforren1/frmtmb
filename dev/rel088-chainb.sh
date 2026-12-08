#!/usr/bin/env bash
# The third R process beside dev/rel088-chain.sh: the lanes' key tables
# (dev/rel088-kt/run-queue.sh, one R process at a time), then silent3's
# alias sweep again on the ten-lane build. Final line "CHAINB END".
#   bash dev/rel088-chainb.sh
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel088 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
bash dev/rel088-kt/run-queue.sh > dev/rel088-log/kt-run.txt 2>&1
echo "KT queue exit $? $(date '+%F %T')"
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/rel088-kt/silent3-silent3-alias-perturb.R > dev/rel088-kt/out/silent3-alias-perturb.txt 2>&1
echo "alias sweep exit $? $(tail -1 dev/rel088-kt/out/silent3-alias-perturb.txt)"
echo "CHAINB END $(date '+%F %T')"
