#!/usr/bin/env bash
# Reviewer: run unpinned copies of sampled test files (check on), one queue.
# Usage: bash dev/startchk-rev-pins.sh <queue name> <file stem>...
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
q=$1; shift
for f in "$@"; do
  echo "$(date +%T) start $f" >> dev/startchk-rev-out/pins-$q.log
  bash dev/fitcorpus/rscript.sh dev/startchk-rev-run.R C:/Users/adf44/source/r/frmtmb-wt-startchk/dev/startchk-rev-pins/testthat/test-$f.R > dev/startchk-rev-out/pin-$f.log 2>&1
  echo "$(date +%T) done $f $(grep '^TOTAL' dev/startchk-rev-out/pin-$f.log)" >> dev/startchk-rev-out/pins-$q.log
done
echo "QUEUE DONE" >> dev/startchk-rev-out/pins-$q.log
