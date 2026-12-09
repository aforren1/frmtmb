#!/usr/bin/env bash
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
bash dev/fitcorpus/rscript.sh dev/dcorpus-rev-hill2.R > dev/dcorpus-rev-hill2.log 2>&1
bash dev/fitcorpus/rscript.sh dev/dcorpus-rev-cumpow2.R > dev/dcorpus-rev-cumpow2.log 2>&1
echo "REV-PROBE2 DRIVER DONE"
