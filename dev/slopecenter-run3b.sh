#!/usr/bin/env bash
# Lane slopecenter, fix round 3: the plain ulp draws, every suite one
# file per process, the drmTMB-gated file, the sessions and R CMD check,
# in that order so that at most two R processes run at once.
# Usage: bash dev/slopecenter-run3b.sh
WT=/c/Users/adf44/source/r/frmtmb-wt-slopecenter
cd "$WT" || exit 1
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
L=dev/slopecenter-log
"$R" dev/slopecenter-ulp.R C:/Users/adf44/source/r/wt-slopecenter-lib r3 > $L/ulp-r3.log 2>&1
echo ULP DONE
export PATH="$PATH:/c/Program Files/R/R-4.6.1/bin:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-slopecenter-lib
rm -rf dev/release/slopecenter-suite-files dev/release/slopecenter-suite.log
bash dev/release/run-par.sh slopecenter-suite $L/jobs-all.txt 2
echo SUITE DONE
FRMTMB_DRMTMB_FIT_TESTS=true "$R" dev/slopecenter-testfile.R after frmtmb \
  tests/testthat/test-drmtmb-agreement.R > $L/t-drmtmb-r3.log 2>&1
echo DRMTMB DONE
rm -rf dev/release/slopecenter-sessions-sessions dev/release/slopecenter-sessions.log
bash dev/release/run-sessions.sh slopecenter-sessions 2
echo SESSIONS DONE
bash dev/slopecenter-check.sh
cp dev/slopecenter-check/check.log $L/check-r3.log
rm -rf dev/slopecenter-check
echo RUN3B DONE
