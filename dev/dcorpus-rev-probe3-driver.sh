#!/usr/bin/env bash
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
while kill -0 3029001 2>/dev/null; do sleep 15; done
bash dev/fitcorpus/rscript.sh dev/dcorpus-rev-loose.R > dev/dcorpus-rev-loose.log 2>&1
bash dev/fitcorpus/rscript.sh dev/dcorpus-rev-run-shift.R C:/Users/adf44/source/r/rellib-r29 dev/dcorpus-rev-out/shift20 d-alias-ri-reml,c-ber-crossed-b,d-nl-pole-reslope,c-ber-rs-b 1 > dev/dcorpus-rev-shift20.log 2>&1
echo "REV-PROBE3 DRIVER DONE"
