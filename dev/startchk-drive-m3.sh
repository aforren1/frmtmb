#!/usr/bin/env bash
# Lane startchk, third measurement run: the [JOIN] sample after fixes A
# and B (the starts run on the centered tape from its own cold start;
# reach 1 without a move no longer warns). Run from the worktree root:
#   bash dev/startchk-drive-m3.sh
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
NEW="C:/Users/adf44/source/r/wt-startchk-lib;C:/Users/adf44/source/r/rellib-r31"
O=dev/startchk-out
J=$O/join-m3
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
bash dev/fitcorpus/rscript.sh dev/startchk-score.R $J $O/join-base $O/timing > $O/score-m3.log 2>&1
bash dev/fitcorpus/rscript.sh dev/startchk-cap.R $J > $O/cap-m3.log 2>&1
bash dev/fitcorpus/rscript.sh dev/startchk-score3.R $J > $O/score3-m3.log 2>&1
echo "STARTCHK DRIVE-M3 DONE rows=$(($(wc -l < $J/results.tsv) - 1)) $(date +%T)"
