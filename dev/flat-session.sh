#!/usr/bin/env bash
# Lane flat: core's whole suite in ONE session, alphabetical order
# (dev/flat-run-session.R, a copy of dev/release/run-session.R with the
# base library rellib-r29), on the lane library. Writes
# dev/flat-out/session-forward.txt; final line "SESSION DRIVER DONE".
#   nohup bash dev/flat-session.sh > dev/flat-out/session-driver.log 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-flat || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-flat-lib"
export FRMTMB_STAN_CACHE=/c/Users/adf44/source/r/frmtmb-wt-flat/dev/stan-cache
export R_PARALLEL_PORT=11891
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/flat-run-session.R frmtmb forward \
  C:/Users/adf44/source/r/frmtmb-wt-flat/tests/testthat \
  > dev/flat-out/session-forward.txt 2>&1
echo "rc=$?"
grep -E '^SESSION|^lib:' dev/flat-out/session-forward.txt
grep -E '^LEAK' dev/flat-out/session-forward.txt | grep -v 'extension session state' | head
grep -E '^RESULT.*cert-flat' dev/flat-out/session-forward.txt
echo "SESSION DRIVER DONE"
