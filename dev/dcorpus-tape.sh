#!/usr/bin/env bash
# Lane dcorpus: reproduces the review's four tape findings (the review's
# own scripts, read-only, run here with their output in dcorpus-tape-*.log)
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
for s in cstape rdm polecheck; do
  bash dev/fitcorpus/rscript.sh dev/dcorpus-rev-$s.R > dev/dcorpus-tape-$s.log 2>&1
done
bash dev/fitcorpus/rscript.sh dev/dcorpus-carpois.R > dev/dcorpus-tape-carpois.log 2>&1
echo "TAPE DONE"
