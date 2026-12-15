#!/usr/bin/env bash
# Lane startchk: replay the draws with a capped start (dev/startchk-cap2.R
# plan) with a cap of 2000 evaluations (FC_CAP), two at a time; then bind.
#   bash dev/startchk-cap2-replay.sh <jobs.txt> <out-dir>
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
NEW="C:/Users/adf44/source/r/wt-startchk-lib;C:/Users/adf44/source/r/rellib-r31"
mkdir -p $2/logs
echo "JOBS $(wc -l < $1) $(date +%T)"
cat $1 | xargs -P 2 -L 1 bash -c \
  'FC_CAP=2000 FC_PREFIX="$3" bash dev/fitcorpus/rscript.sh dev/startchk-corpus/run.R "$0" "$1" "$2" 0 > "$1/logs/$2.log" 2>&1' "$NEW" "$2"
bash dev/fitcorpus/rscript.sh dev/startchk-corpus/bind.R $2 > $2/logs/bind.log 2>&1
echo "CAP2 REPLAY DONE $(date +%T)"
