#!/usr/bin/env bash
# The verification runs of the 0.89.0 consolidation on rellib-r30, one
# stage per call, adapted from dev/rel088-verify.sh. Every stage reads
# brms 2.24.0 and mice 3.20.0 from the user library
# library.
#   focus  the round's new and changed test files and the merge steps'
#          files (dev/rel089-log/focus.jobs), every gate on
#   base   the same files on rellib-r29 (0.88.0) with brms 2.24.0: the
#          round's new tests seen to fail before
#   plain  every file of the nine suites, one per process, NOT_CRAN only
#   ref    the same with every gate on (brms, drmTMB, fuzz, scale)
#   ob     dev/rel089-log/ob.jobs under OpenBLAS 0.3.26 and 0.3.32 with
#          LAPACK, 4 threads; OB_CORETYPE names the run
#
#   bash dev/rel089-verify.sh <stage> [N]
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/rel089-env.sh
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r30
UP=base
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
cd "$ROOT" || exit 1
N="${2:-2}"
V=dev/rel089-log/verify.txt
echo "$(date '+%F %T') $1 start N=$N" >> $V
case "$1" in
  focus) bash dev/ciharden-scan.sh r089-focus ref "$UP" "$N" dev/rel089-log/focus.jobs >> $V 2>&1;;
  base) ROUND_BASE=C:/Users/adf44/source/r/rellib-r29 bash dev/ciharden-scan.sh r089-focus-r29 ref "$UP" "$N" dev/rel089-log/focus.jobs >> $V 2>&1;;
  plain) CIHARDEN_UNGATED=true bash dev/ciharden-scan.sh r089-plain ref "$UP" "$N" >> $V 2>&1;;
  ref) bash dev/ciharden-scan.sh r089-ref ref "$UP" "$N" >> $V 2>&1;;
  *) echo "unknown stage $1"; exit 1;;
esac
echo "$(date '+%F %T') $1 done" >> $V
