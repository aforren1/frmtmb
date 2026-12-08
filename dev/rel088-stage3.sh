#!/usr/bin/env bash
# Stage 3 of the 0.88.0 consolidation (lane routeb merged): install, the
# slopes2 multi-start cost alone (base and merged arms, one process), then
# the focus tier on routeb's files beside the slopes2 and seremeas key
# tables, then the recorded survey and the translator audit. At most 3 R
# processes. Final line "STAGE3 END".
#   bash dev/rel088-stage3.sh
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel088 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
L=dev/rel088-log
bash dev/rel088-install.sh C:/Users/adf44/source/r/rellib-r28 > $L/install-5.txt 2>&1
grep -E "unchanged|CHANGED|ERROR|INSTALL DONE|^frmtmb " $L/install-5.txt
echo "install done $(date '+%F %T')"
bash dev/rel088-kt/run-queue.sh slopes2-mscost-base slopes2-mscost-lib slopes2-mscostsum > $L/kt3-cost.txt 2>&1
echo "cost done $(date '+%F %T')"
( NOT_CRAN=true bash dev/release/run-par.sh rel088-focus3 $L/focus3.list 2 > $L/focus3.out 2>&1
  FRMTMB_BRMS_FIT_TESTS=true FRMTMB_DRMTMB_FIT_TESTS=true FRMTMB_FUZZ=true FRMTMB_SCALE_TESTS=true \
    NOT_CRAN=true bash dev/release/run-par.sh rel088-focus3g $L/focus3.list 2 >> $L/focus3.out 2>&1 ) &
bash dev/rel088-kt/run-queue.sh 'slopes2-ms-*' 'slopes2-mssum-*' 'seremeas-*' > $L/kt3-rest.txt 2>&1 &
wait
echo "focus and key tables done $(date '+%F %T')"
bash dev/rel088-survey.sh all > $L/survey3-run.txt 2>&1
bash dev/rel088-audit.sh > $L/audit3.txt 2>&1
tail -3 $L/survey.txt; tail -3 $L/audit3.txt
echo "STAGE3 END $(date '+%F %T')"
