#!/usr/bin/env bash
# Lane trunc: the reruns after the review's fixes, two at a time.
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
export NOT_CRAN=true
: > dev/trunc-out/jobs-fix.txt
for f in test-trunc-tails test-cens-trunc test-families-extreme; do
  echo "frmtmb tests/testthat/$f.R" >> dev/trunc-out/jobs-fix.txt
done
TRUNC_ARM=lane FRMTMB_BRMS_FIT_TESTS=false bash dev/trunc-par.sh fixrun dev/trunc-out/jobs-fix.txt 2
echo "frmtmb tests/testthat/test-brms-lik-cdfs.R" > dev/trunc-out/jobs-fixg.txt
TRUNC_ARM=lane FRMTMB_BRMS_FIT_TESTS=true bash dev/trunc-par.sh fixrung dev/trunc-out/jobs-fixg.txt 1
echo "FIXRUN DONE"
