#!/usr/bin/env bash
# Lane startchk, measurement run: the [JOIN] sample on the build with the
# starts in each parameter's units and no evaluation cap (1000), whose
# per-start traces set the cap; then the cost base, rellib-r31 against
# this build with the check off, two rounds, each pair run side by side.
# Run from the worktree root:  bash dev/startchk-drive-m.sh
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
NEW="C:/Users/adf44/source/r/wt-startchk-lib;C:/Users/adf44/source/r/rellib-r31"
OLD="C:/Users/adf44/source/r/rellib-r31"
O=dev/startchk-out
J=$O/join-m
mkdir -p $J/logs
ids=$(cut -f1 $O/join-base/results.tsv | tail -n +2 | sort -u)
def=$(echo "$ids" | grep '^d-')
rest=$(echo "$ids" | grep -v '^d-')
echo "START $(date +%T)"
echo "$def" | FC_MAX_DRAWS=5 xargs -P 2 -I{} bash -c \
  'bash dev/fitcorpus/rscript.sh dev/startchk-corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$NEW" $J
echo "$rest" | FC_MAX_DRAWS=1 xargs -P 2 -I{} bash -c \
  'bash dev/fitcorpus/rscript.sh dev/startchk-corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$NEW" $J
bash dev/fitcorpus/rscript.sh dev/startchk-corpus/bind.R $J > $J/logs/bind.log 2>&1
echo "ARM $J $(tail -n 1 $J/logs/bind.log) $(date +%T)"
T=$O/tbase
mkdir -p $T
for r in 1 2; do
  bash dev/fitcorpus/rscript.sh dev/startchk-timing-base.R "$OLD" $T/r31-$r.tsv $O/timing-ids.txt r31 > $T/r31-$r.log 2>&1 &
  bash dev/fitcorpus/rscript.sh dev/startchk-timing-base.R "$NEW" $T/off-$r.tsv $O/timing-ids.txt off > $T/off-$r.log 2>&1 &
  wait
  echo "TBASE round $r $(date +%T)"
done
echo "STARTCHK DRIVE-M DONE rows=$(($(wc -l < $J/results.tsv) - 1)) tbase=$(ls $T/*.tsv | wc -l) $(date +%T)"
