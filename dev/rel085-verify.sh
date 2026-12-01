#!/usr/bin/env bash
# The verification runs of the 0.85.0 consolidation on rellib-r24,
# adapted from dev/rel084-verify.sh, one stage per call:
#   focus  the round's changed test files (dev/rel085-log/focus.jobs),
#          every gate on
#   base   the same files on rellib-r23 (0.84.0), every gate on: the
#          round's new tests seen to fail before
#   plain  every file of the nine suites, one per process, NOT_CRAN only
#   ref    the same with every gate on (brms, drmTMB, fuzz, scale)
#   ob     the brief's numeric files (dev/rel085-log/ob.jobs) under
#          OpenBLAS 0.3.26 and 0.3.32, BLAS and LAPACK, 4 threads;
#          OB_CORETYPE names the run (Haswell or unset)
#
#   bash dev/rel085-verify.sh <stage> [N]
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/rel085-env.sh
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r24
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel085
cd "$ROOT" || exit 1
N="${2:-2}"
V=dev/rel085-log/verify.txt
echo "$(date '+%F %T') $1 start N=$N" >> $V
case "$1" in
  focus) bash dev/ciharden-scan.sh r085-focus ref base "$N" dev/rel085-log/focus.jobs >> $V 2>&1;;
  base) ROUND_BASE=C:/Users/adf44/source/r/rellib-r23 bash dev/ciharden-scan.sh r085-focus-r23 ref base "$N" dev/rel085-log/focus.jobs >> $V 2>&1;;
  plain) CIHARDEN_UNGATED=true bash dev/ciharden-scan.sh r085-plain ref base "$N" >> $V 2>&1;;
  ref) bash dev/ciharden-scan.sh r085-ref ref base "$N" >> $V 2>&1;;
  ob)
    ct="${OPENBLAS_CORETYPE:-unset}"
    bash dev/ciharden-scan.sh r085-ob26-$ct ob0.3.26-lapack-t4 base "$N" dev/rel085-log/ob.jobs >> $V 2>&1
    bash dev/ciharden-scan.sh r085-ob32-$ct ob0.3.32-lapack-t4 base "$N" dev/rel085-log/ob.jobs >> $V 2>&1;;
  *) echo "unknown stage $1"; exit 1;;
esac
echo "$(date '+%F %T') $1 done" >> $V
