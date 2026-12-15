#!/usr/bin/env bash
# Lane startchk: probe 13 on each test file named, one R process at a
# time, a log per file in dev/startchk-out/p13/.
#   bash dev/startchk-probe13-batch.sh <tag> <file>...
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
tag=$1; shift
mkdir -p dev/startchk-out/p13
for f in "$@"; do
  b=$(basename "$f" .R)
  bash dev/fitcorpus/rscript.sh dev/startchk-probe13.R "$f" > "dev/startchk-out/p13/$tag-$b.log" 2>&1
  echo "DONE $f"
done
echo "BATCH $tag DONE"
