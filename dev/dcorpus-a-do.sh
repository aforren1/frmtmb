#!/usr/bin/env bash
# Scratch (lane dcorpus, helper a): reference, then a two-draw check, of
# each case named, one R process at a time. Run from the worktree root.
#   bash dev/dcorpus-a-do.sh <id> [<id> ...]
lib=C:/Users/adf44/source/r/rellib-r29
for id in "$@"; do
  bash dev/fitcorpus/rscript.sh dev/fitcorpus/reference.R $lib "$id" \
    > "dev/dcorpus-a-ref-$id.log" 2>&1
  grep "^$id" "dev/dcorpus-a-ref-$id.log"
  grep "REFERENCE ERROR" "dev/dcorpus-a-ref-$id.log"
  FC_MAX_DRAWS=2 bash dev/fitcorpus/rscript.sh dev/fitcorpus/run.R $lib \
    dev/dcorpus-out/a-check "$id" > "dev/dcorpus-a-chk-$id.log" 2>&1
  grep "^$id" "dev/dcorpus-a-chk-$id.log"
done
echo "DO DONE"
