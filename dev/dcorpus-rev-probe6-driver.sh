#!/usr/bin/env bash
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
until grep -q "BEAT DONE" dev/dcorpus-rev-beat3.log; do sleep 15; done
bash dev/fitcorpus/rscript.sh dev/dcorpus-rev-rdm.R > dev/dcorpus-rev-rdm.log 2>&1
echo "REV-PROBE6 DRIVER DONE"
