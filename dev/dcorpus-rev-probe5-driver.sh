#!/usr/bin/env bash
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
while kill -0 3029287 2>/dev/null; do sleep 15; done
bash dev/fitcorpus/rscript.sh dev/dcorpus-rev-cstape.R > dev/dcorpus-rev-cstape.log 2>&1
echo "REV-PROBE5 DRIVER DONE"
