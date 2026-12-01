#!/usr/bin/env bash
# Lane slopecenter, fix round 4: install, the ulp draws, OpenBLAS, every
# suite one file per process, the drmTMB-gated file and R CMD check, in
# that order so that at most two R processes run at once.
# Usage: bash dev/slopecenter-run4b.sh <tag>
WT=/c/Users/adf44/source/r/frmtmb-wt-slopecenter
cd "$WT" || exit 1
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
L=dev/slopecenter-log
bash dev/slopecenter-install.sh $1
echo INSTALL DONE
"$R" dev/slopecenter-ulp.R C:/Users/adf44/source/r/wt-slopecenter-lib $1 > $L/ulp-$1.log 2>&1
echo ULP DONE
bash dev/slopecenter-obrun.sh $1 > $L/obrun-$1.log 2>&1
echo OBRUN DONE
(
  export PATH="$PATH:/c/Program Files/R/R-4.6.1/bin:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
  export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
  export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-slopecenter-lib
  rm -rf dev/release/slopecenter-suite-files dev/release/slopecenter-suite.log
  bash dev/release/run-par.sh slopecenter-suite $L/jobs-all.txt 2
  echo SUITE DONE
  FRMTMB_DRMTMB_FIT_TESTS=true "$R" dev/slopecenter-testfile.R after frmtmb \
    tests/testthat/test-drmtmb-agreement.R > $L/t-drmtmb-$1.log 2>&1
  echo DRMTMB DONE
)
bash dev/slopecenter-check.sh
cp dev/slopecenter-check/check.log $L/check-$1.log
rm -rf dev/slopecenter-check
echo RUN4B DONE
