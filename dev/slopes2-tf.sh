#!/bin/bash
# Lane slopes2: one test file in one R process through
# dev/release/run-tests.R. Usage: bash dev/slopes2-tf.sh <lib|base> <pkg> <file> <log>
cd /c/Users/adf44/source/r/frmtmb-wt-slopes2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-slopes2/dev/stan-cache
if [ "$1" = lib ]; then
  export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-slopes2-lib;C:/Users/adf44/source/r/rellib-r27"
else
  export FRMTMB_RELLIB="C:/Users/adf44/source/r/rellib-r27"
fi
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/release/run-tests.R $2 $3 > $4 2>&1
grep -E "^RESULT|^lib:" $4
