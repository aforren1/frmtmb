#!/usr/bin/env bash
# Lane gpjoint: after the test-gp-start.R expectation for refit() was
# updated, the file one process (plain and gated tiers), then R CMD check
# --as-cran of core.
#   nohup bash dev/gpjoint-final5.sh > dev/gpjoint-out/final5-driver.log 2>&1 &
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
OUT=dev/gpjoint-out
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-gpjoint/dev/stan-cache
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
echo "START $(date +%H:%M:%S)"
"$RS" dev/gpjoint-test.R lane frmtmb tests/testthat/test-gp-start.R > $OUT/t5-gpstart.txt 2>&1
echo "PLAIN $(grep -a '^RESULT' $OUT/t5-gpstart.txt)"
FRMTMB_BRMS_FIT_TESTS=true "$RS" dev/gpjoint-test.R lane frmtmb tests/testthat/test-gp-start.R > $OUT/t5-gpstart-gated.txt 2>&1
echo "GATED $(grep -a '^RESULT' $OUT/t5-gpstart-gated.txt)"
bash dev/gpjoint-check.sh
echo "FINAL5 DRIVER DONE $(date +%H:%M:%S)"
