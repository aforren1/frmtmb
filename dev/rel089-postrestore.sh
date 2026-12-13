#!/usr/bin/env bash
# After the docs rerun (msys PID $1) ends, one R process at a time: the
# two results that moved after the user-library restore of 2026-12-11
# (test-quadrature-defects.R's unsettled warning, test-stan-control.R's
# divergence count) on rellib-r29 (0.88.0), to tell the restored library
# from the release; then survey pair p072 alone on rellib-r30, timed, to
# see whether the survey's added ~36 s per pair is a first-run cost.
# Final line "POSTRESTORE END" in dev/rel089-log/postrestore-run.txt.
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/rel089-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
while kill -0 "$1" 2>/dev/null; do sleep 20; done
ROUND_BASE=C:/Users/adf44/source/r/rellib-r29 bash dev/ciharden-scan.sh r089-postrestore-r29 ref base 1 dev/rel089-log/postrestore.jobs > dev/rel089-log/postrestore-r29.txt 2>&1
cat dev/ciharden-log/r089-postrestore-r29.sum
rm -rf dev/rel089-log/p072-out; mkdir -p dev/rel089-log/p072-out
t0=$(date +%s)
FRMTMB_EQUIV_LIB="C:/Users/adf44/source/r/rellib-r30;C:/Users/adf44/source/r/rellib-r29" \
  "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/equiv-measure.R p072 dev/rel089-log/p072-out > dev/rel089-log/p072-alone.txt 2>&1
echo "p072 alone: exit $? wall $(( $(date +%s) - t0 )) s; seconds column $(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="\"seconds\""||$i=="seconds") c=i} NR==2{print $c}' dev/rel089-log/p072-out/p072.tsv 2>/dev/null)"
echo "POSTRESTORE END $(date '+%F %T')"
