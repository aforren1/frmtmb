#!/usr/bin/env bash
# Lane flat, punch list: the same one-session core run as
# dev/flat-session.sh on the base build rellib-r29 (FRMTMB_RELLIB unset)
# and the base tests (dev/flat-basetests/: tests/testthat without the new
# test-cert-flat.R), to see whether its LEAK lines are the base's.
# Writes dev/flat-out/session-base-forward.txt; final line
# "BASE SESSION DONE".
cd /c/Users/adf44/source/r/frmtmb-wt-flat || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
unset FRMTMB_RELLIB
export FRMTMB_STAN_CACHE=/c/Users/adf44/source/r/frmtmb-wt-flat/dev/stan-cache
export R_PARALLEL_PORT=11893
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/flat-run-session.R frmtmb forward \
  C:/Users/adf44/source/r/frmtmb-wt-flat/dev/flat-basetests \
  > dev/flat-out/session-base-forward.txt 2>&1
echo "rc=$?"
grep -E '^SESSION|^lib: frmtmb ' dev/flat-out/session-base-forward.txt
grep -E '^LEAK' dev/flat-out/session-base-forward.txt
echo "BASE SESSION DONE"
