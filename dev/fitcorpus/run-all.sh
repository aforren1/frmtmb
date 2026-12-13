#!/usr/bin/env bash
# Runs run.R one process per case, two processes at a time, then binds
# the rows into <out>/results.tsv (a last run.R over an empty subset is
# not needed: bind.R does it). Run from the worktree root:
#   bash dev/fitcorpus/run-all.sh <library> <out-dir> [subset] [trace]
# <subset>: all, quick, DEFECT, CONTROL or ids separated by commas.
set -u
lib="$1"; out="$2"; subset="${3:-all}"; trace="${4:-1}"
mkdir -p "$out/logs"
case "$subset" in
  all) ids=$(ls dev/fitcorpus/cases | sed 's/[.]R$//') ;;
  DEFECT) ids=$(ls dev/fitcorpus/cases | grep '^d-' | sed 's/[.]R$//') ;;
  CONTROL) ids=$(ls dev/fitcorpus/cases | grep '^c-' | sed 's/[.]R$//') ;;
  NOREPRO) ids=$(ls dev/fitcorpus/cases | grep "^n-" | sed "s/[.]R$//") ;;
  quick) ids=$(tail -n +2 dev/fitcorpus/data/quick.tsv | cut -f1) ;;
  *) ids=$(echo "$subset" | tr ',' '\n') ;;
esac
echo "$ids" | xargs -P 2 -I{} bash -c \
  'bash dev/fitcorpus/rscript.sh dev/fitcorpus/run.R "$0" "$1" {} "$2" > "$1/logs/{}.log" 2>&1' \
  "$lib" "$out" "$trace"
bash dev/fitcorpus/rscript.sh dev/fitcorpus/bind.R "$out" > "$out/logs/bind.log" 2>&1
echo "RUN-ALL DONE $(echo "$ids" | wc -l) cases; $(tail -n 1 "$out/logs/bind.log")"
