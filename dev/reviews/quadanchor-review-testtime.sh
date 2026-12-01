#!/usr/bin/env bash
# Review of lane quadanchor: time quadrature test files on rellib-r23 and
# on the lane library, the two arms of each file side by side (two R
# processes), files one after another.
#   bash quadanchor-review-testtime.sh <tag> <file...>
set -u
TAG="$1"; shift
cd /c/Users/adf44/source/r/frmtmb-wt-quadanchor/dev/reviews
for f in "$@"; do
  b=$(basename "$f" .R)
  bash quadanchor-review-run.sh "tt-$TAG-base-$b" quadanchor-review-testtime.R base "$f" &
  bash quadanchor-review-run.sh "tt-$TAG-lib-$b" quadanchor-review-testtime.R lib "$f" &
  wait
done
echo "TESTTIME $TAG DONE"
