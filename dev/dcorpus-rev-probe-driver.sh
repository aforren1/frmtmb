#!/usr/bin/env bash
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
for p in alias inhaler noint hill cumpow; do
  bash dev/fitcorpus/rscript.sh dev/dcorpus-rev-probe.R $p > dev/dcorpus-rev-probe-$p.log 2>&1
done
echo "REV-PROBE DRIVER DONE"
