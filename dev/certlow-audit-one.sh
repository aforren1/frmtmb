#!/usr/bin/env bash
# One test file under the lane library (arm after) or rellib-r31 alone
# (arm before). Usage: bash dev/certlow-one.sh <after|before> <pkg> <file>
arm="$1"; p="$2"; f="$3"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
if [ "$arm" = after ]; then export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-certlow-lib"; else unset FRMTMB_RELLIB; fi
exec "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" C:/Users/adf44/source/r/frmtmb-wt-certlow/dev/certlow-audit-run.R "$p" "$f"
