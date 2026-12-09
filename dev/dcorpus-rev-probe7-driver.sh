#!/usr/bin/env bash
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
until grep -q "REV-PROBE6 DRIVER DONE" dev/dcorpus-rev-probe6-driver.log; do sleep 15; done
bash dev/fitcorpus/rscript.sh dev/dcorpus-rev-polecheck.R > dev/dcorpus-rev-polecheck.log 2>&1
echo "REV-PROBE7 DRIVER DONE"
