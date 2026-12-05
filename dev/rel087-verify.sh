#!/usr/bin/env bash
# The verification runs of the 0.87.0 consolidation on rellib-r26, one
# stage per call, adapted from dev/rel086-verify.sh. Every stage puts
# uplib-r87 (brms 2.24.0, mice 3.20.0) ahead of the build: the user
# library still holds brms 2.23.0 and mice 3.19.0.
#   focus  the round's new and changed test files and the merge steps'
#          files (dev/rel087-log/focus.jobs), every gate on
#   base   the same files on rellib-r25 (0.86.0) with brms 2.24.0: the
#          round's new tests seen to fail before
#   plain  every file of the nine suites, one per process, NOT_CRAN only
#   ref    the same with every gate on (brms, drmTMB, fuzz, scale)
#   ob     dev/rel087-log/ob.jobs under OpenBLAS 0.3.26 and 0.3.32 with
#          LAPACK, 4 threads; OB_CORETYPE names the run
#
#   bash dev/rel087-verify.sh <stage> [N]
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-env.sh
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r26
UP=C:/Users/adf44/source/r/uplib-r87
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel087
cd "$ROOT" || exit 1
N="${2:-2}"
V=dev/rel087-log/verify.txt
echo "$(date '+%F %T') $1 start N=$N" >> $V
case "$1" in
  focus) bash dev/ciharden-scan.sh r087-focus ref "$UP" "$N" dev/rel087-log/focus.jobs >> $V 2>&1;;
  base) ROUND_BASE=C:/Users/adf44/source/r/rellib-r25 bash dev/ciharden-scan.sh r087-focus-r25 ref "$UP" "$N" dev/rel087-log/focus.jobs >> $V 2>&1;;
  plain) CIHARDEN_UNGATED=true bash dev/ciharden-scan.sh r087-plain ref "$UP" "$N" >> $V 2>&1;;
  ref) bash dev/ciharden-scan.sh r087-ref ref "$UP" "$N" >> $V 2>&1;;
  *) echo "unknown stage $1"; exit 1;;
esac
echo "$(date '+%F %T') $1 done" >> $V
