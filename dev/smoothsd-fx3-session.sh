#!/bin/bash
# Lane smoothsd, fix round 3: core's suite in one session, forward order
# (dev/release/run-session.R), on the lane's library, into
# dev/release/smoothsd-suite-fx3sess-sessions/frmtmb--forward.txt.
cd /c/Users/adf44/source/r/frmtmb-wt-smoothsd
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-smoothsd-lib
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-smoothsd/dev/stan-cache
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
out=dev/release/smoothsd-suite-fx3sess-sessions
mkdir -p $out
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/release/run-session.R \
  frmtmb forward C:/Users/adf44/source/r/frmtmb-wt-smoothsd/tests/testthat \
  > $out/frmtmb--forward.txt 2>&1
