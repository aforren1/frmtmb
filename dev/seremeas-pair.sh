#!/usr/bin/env bash
# Lane seremeas: two core test files at once through dev/seremeas-run-tests.R
# on the lane's build, se_axis_remeasure() traced into dev/seremeas-fix-out/trace6.
#   bash dev/seremeas-pair.sh <file1> <file2>
WT=/c/Users/adf44/source/r/frmtmb-wt-seremeas
cd "$WT" || exit 1
export SEREMEAS_TRACE=$WT/dev/seremeas-fix-out/trace6
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-seremeas-lib;C:/Users/adf44/source/r/rellib-r27"
export FRMTMB_BRMS_FIT_TESTS=true
for f in "$@"; do
  b=$(basename "$f" .R)
  bash dev/seremeas-run.sh dev/seremeas-run-tests.R frmtmb "tests/testthat/$f" \
    > "dev/seremeas-fix-out/t-$b.log" 2>&1 &
done
wait
for f in "$@"; do
  b=$(basename "$f" .R)
  grep -a "^RESULT\|^DETAIL F\|^DETAIL E\|^DETAIL W" "dev/seremeas-fix-out/t-$b.log" | cut -c1-250
done
