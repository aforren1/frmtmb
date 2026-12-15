#!/usr/bin/env bash
# Lane startchk: the [JOIN] sample (DEFECT draws 0 to 4, NOREPRO and
# CONTROL draw 0) on the lane's build and on rellib-r31, then the
# interleaved timing of the lane's build. Two R processes at a time.
# Run from the worktree root:  bash dev/startchk-drive1.sh
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
NEW="C:/Users/adf44/source/r/wt-startchk-lib;C:/Users/adf44/source/r/rellib-r31"
OLD="C:/Users/adf44/source/r/rellib-r31"
O=dev/startchk-out
all=$(ls dev/startchk-corpus/cases | sed 's/[.]R$//')
def=$(echo "$all" | grep '^d-')
rest=$(echo "$all" | grep -v '^d-')
arm() {  # <lib> <out>
  mkdir -p "$2/logs"
  echo "$def" | FC_MAX_DRAWS=5 xargs -P 2 -I{} bash -c \
    'bash dev/fitcorpus/rscript.sh dev/startchk-corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$1" "$2"
  echo "$rest" | FC_MAX_DRAWS=1 xargs -P 2 -I{} bash -c \
    'bash dev/fitcorpus/rscript.sh dev/startchk-corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$1" "$2"
  bash dev/fitcorpus/rscript.sh dev/startchk-corpus/bind.R "$2" > "$2/logs/bind.log" 2>&1
  echo "ARM $2 $(tail -n 1 "$2/logs/bind.log") $(date +%T)"
}
echo "START $(date +%T)"
arm "$NEW" $O/join-new
arm "$OLD" $O/join-base
bash dev/fitcorpus/rscript.sh dev/startchk-pick-timing.R $O/join-new > $O/timing-ids.txt 2> $O/timing-pick.log
mkdir -p $O/timing/logs
cat $O/timing-ids.txt | xargs -P 2 -I{} bash -c \
  'bash dev/fitcorpus/rscript.sh dev/startchk-timing.R "$0" dev/startchk-out/timing {} > dev/startchk-out/timing/logs/{}.log 2>&1' "$NEW"
echo "STARTCHK DRIVE1 DONE timing=$(ls $O/timing/*.tsv 2>/dev/null | wc -l) of $(wc -l < $O/timing-ids.txt) $(date +%T)"
