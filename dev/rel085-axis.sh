#!/usr/bin/env bash
# Merge step 2's axis-rule check: lane cumse's se_axis_remeasure() turns
# cov_from_hessian()'s result into tier 3, which would drop the factor
# lane slopecenter's route (b) returns (prefit_cov()) if the rule fired on
# such a fit. The test files of slopecenter, smoothsd, autoscale and the
# SE checks run with cumse's trace hook (dev/cumse-r2hook.R as
# R_PROFILE_USER), which prints "CUMSE-AXIS" for every call that changed
# a Hessian. One R process; final line "AXIS END".
#   nohup bash dev/rel085-axis.sh > dev/rel085-log/axis-run.txt 2>&1 &
cd C:/Users/adf44/source/r/frmtmb-wt-rel085 || exit 1
. dev/rel085-env.sh
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r24
export R_PROFILE_USER=C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/cumse-r2hook.R
bash dev/ciharden-scan.sh r085-axis ref base 1 dev/rel085-log/axis.jobs
cat dev/ciharden-log/r085-axis.sum
for f in dev/ciharden-log/r085-axis-suite/*.txt; do
  echo "$(basename "$f"): CUMSE-AXIS lines $(grep -c '^CUMSE-AXIS' "$f")"
done
echo "AXIS END $(date '+%F %T')"
