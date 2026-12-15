#!/usr/bin/env bash
# Lane startchk, fifth measurement run: the [JOIN] sample after fixes A to E and
# the no-maximum rule without gp_white (the final build of the round).
#   bash dev/startchk-drive-m5.sh
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
NEW="C:/Users/adf44/source/r/wt-startchk-lib;C:/Users/adf44/source/r/rellib-r31"
O=dev/startchk-out
J=$O/join-m5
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
bash dev/fitcorpus/rscript.sh dev/startchk-score.R $J $O/join-base $O/timing > $O/score-m5.log 2>&1
bash dev/fitcorpus/rscript.sh dev/startchk-cap.R $J > $O/cap-m5.log 2>&1
bash dev/fitcorpus/rscript.sh dev/startchk-score3.R $J $O/join-m3 > $O/score3-m5.log 2>&1
echo "STARTCHK DRIVE-M5 DONE rows=$(($(wc -l < $J/results.tsv) - 1)) $(date +%T)"
