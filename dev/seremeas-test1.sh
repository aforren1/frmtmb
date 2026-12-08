#!/usr/bin/env bash
# Lane seremeas: one test file in one R process through
# dev/release/run-tests.R, on the lane's build or the base.
#   bash dev/seremeas-test1.sh <base|lane> <package> <test file>
arm="$1"; p="$2"; f="$3"
if [ "$arm" = lane ]; then
  export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-seremeas-lib;C:/Users/adf44/source/r/rellib-r27"
else
  export FRMTMB_RELLIB="C:/Users/adf44/source/r/rellib-r27"
fi
export FRMTMB_BRMS_FIT_TESTS=true
exec bash /c/Users/adf44/source/r/frmtmb-wt-seremeas/dev/seremeas-run.sh \
  /c/Users/adf44/source/r/frmtmb-wt-seremeas/dev/release/run-tests.R "$p" "$f"
