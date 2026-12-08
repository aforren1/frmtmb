#!/usr/bin/env bash
# Lane slopes2, after run3: install the verbose-line fix; test-verbose.R
# and test-autoscale.R on the lane library, test-autoscale.R on
# rellib-r27 (the starts test seen failing), then R CMD check --as-cran.
# One R process at a time.
# Usage: nohup bash dev/slopes2-run4.sh <tag> > dev/slopes2-log/run4-<tag>.log 2>&1 &
tag=$1
cd /c/Users/adf44/source/r/frmtmb-wt-slopes2 || exit 1
L=dev/slopes2-log
echo "START $(date)"
out=$(bash dev/slopes2-install.sh $tag)
echo "$out"
case "$out" in *"exit 0"*) ;; *) echo "RUN4 FAILED at install"; exit 1;; esac
grep -q "ROX DONE" $L/rox-$tag.log || { echo "RUN4 FAILED at roxygen"; exit 1; }
bash dev/slopes2-tf.sh lib frmtmb tests/testthat/test-verbose.R $L/t-verbose-lib-$tag.log
bash dev/slopes2-tf.sh lib frmtmb tests/testthat/test-autoscale.R $L/t-autoscale-lib-$tag.log
bash dev/slopes2-tf.sh base frmtmb tests/testthat/test-autoscale.R $L/t-autoscale-base-$tag.log
grep DETAIL $L/t-autoscale-base-$tag.log | cut -c1-220
bash dev/slopes2-check.sh
cp dev/slopes2-check/check.log $L/check-$tag.log
rm -rf dev/slopes2-check
echo "CHECK $(grep -a '^Status' $L/check-$tag.log)"
echo "RUN4 DONE $(date)"
