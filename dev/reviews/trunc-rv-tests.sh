#!/usr/bin/env bash
# Reviewer of lane trunc: the censoring, truncation and CDF test files on
# the lane build, one file per R process, one process at a time.
cd /c/Users/adf44/source/r/frmtmb-wt-trunc || exit 1
out=dev/reviews/trunc-rv-out/tests.log
: > "$out"
export NOT_CRAN=true
for f in test-trunc-tails.R test-cens-trunc.R test-cens-windows.R \
         test-cens-lccdf.R test-cdfs.R test-families-extreme.R \
         test-trunc-postfit.R test-osa-cdf.R test-mixture-reference.R \
         test-dharma-cens.R test-cdf-slot-name.R test-nl-stan-funs.R; do
  TRUNC_ARM=lane "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/trunc-runtest.R frmtmb "tests/testthat/$f" 2>&1 | grep -E "^(RESULT|lib:|\[)" >> "$out"
done
TRUNC_ARM=lane "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/trunc-runtest.R frmtmb.sample "extensions/frmtmb.sample/tests/testthat/test-loo-newdata-fitted.R" 2>&1 | grep -E "^(RESULT|lib:|\[)" >> "$out"
echo "DONE trunc-rv-tests" >> "$out"
