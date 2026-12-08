#!/usr/bin/env bash
# Lane slopes2, fix after the last pass: test-ranef-centered.R on the
# lane library and on rellib-r27 (seen failing), then R CMD check
# --as-cran of core. One R process at a time.
# Usage: nohup bash dev/slopes2-run2.sh <tag> > dev/slopes2-log/run2-<tag>.log 2>&1 &
tag=$1
cd /c/Users/adf44/source/r/frmtmb-wt-slopes2 || exit 1
L=dev/slopes2-log
echo "START $(date)"
bash dev/slopes2-tf.sh lib frmtmb tests/testthat/test-ranef-centered.R $L/t-ranefc-lib-$tag.log
bash dev/slopes2-tf.sh base frmtmb tests/testthat/test-ranef-centered.R $L/t-ranefc-base-$tag.log
bash dev/slopes2-check.sh
cp dev/slopes2-check/check.log $L/check-$tag.log
rm -rf dev/slopes2-check
echo "CHECK $(grep -a '^Status' $L/check-$tag.log)"
echo "RUN2 DONE $(date)"
