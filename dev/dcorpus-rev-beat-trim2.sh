#!/usr/bin/env bash
# Reviewer: once beat1 has done its DEFECT cases (d-slope-noint printed),
# stop it (Windows pid 162260; its controls run in beat3) and run
# d-gau1e5-sdzero alone.
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
until grep -q "^d-slope-noint" dev/dcorpus-rev-beat.log || ! kill -0 3028149 2>/dev/null; do sleep 15; done
taskkill //PID 162260 //F
while tasklist //FI "PID eq 162260" | grep -q Rscript; do sleep 2; done
bash dev/fitcorpus/rscript.sh dev/dcorpus-rev-beat.R d-gau1e5-sdzero dev/dcorpus-rev-beat4.tsv 500 150 > dev/dcorpus-rev-beat4.log 2>&1
echo "REV-BEAT-TRIM DONE"
