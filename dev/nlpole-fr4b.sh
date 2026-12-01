#!/usr/bin/env bash
# Lane nlpole fix round 4: the rounding designs and the core suite in one
# R session, forward order (dev/release/run-session.R), on install 21,
# side by side. Logs dev/nlpole-out/fr4/.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-nlpole-lib
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-nlpole/dev/stan-cache
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/nlpole-out/fr4
NLPOLE_ARM=after "$RS" dev/nlpole-ulp.R > $O/ulp-after21.txt 2>&1 &
"$RS" dev/release/run-session.R frmtmb forward \
  "$PWD/tests/testthat" > $O/sess-frmtmb-forward.txt 2>&1 &
wait
echo "FR4B DONE"
