#!/usr/bin/env bash
# Helper b of lane dcorpus: the reference, then a 2-draw check, of each
# case named, one R process at a time.
#   bash dev/dcorpus-b-refdrv.sh <id> [<id> ...]
cd "$(dirname "$0")/.." || exit 1
LIB=C:/Users/adf44/source/r/rellib-r29
for id in "$@"; do
  bash dev/fitcorpus/rscript.sh dev/fitcorpus/reference.R "$LIB" "$id" \
    > "dev/dcorpus-b-ref-$id.log" 2>&1
  FC_MAX_DRAWS=2 bash dev/fitcorpus/rscript.sh dev/fitcorpus/run.R "$LIB" \
    dev/dcorpus-out/b-check "$id" > "dev/dcorpus-b-chk-$id.log" 2>&1
  echo "DONE $id $(date +%H:%M:%S)"
done
echo "DRIVER END"
