#!/usr/bin/env bash
# M1(a): one test file of the scratch merge under its scratch library.
# Usage: bash dev/certlow-merge-one.sh <file under the merge's tests/testthat>
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_RELLIB="C:/Users/adf44/source/r/frmtmb-wt-certlow/dev/certlow-merge-lib;C:/Users/adf44/source/r/wt-certlow-lib"
exec "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" C:/Users/adf44/source/r/frmtmb-wt-certlow/dev/certlow-run-tests.R frmtmb C:/Users/adf44/source/r/frmtmb-wt-certlow/dev/certlow-merge-pkg/tests/testthat/"$1"
