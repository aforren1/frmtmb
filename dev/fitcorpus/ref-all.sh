#!/usr/bin/env bash
# Computes the reference of every case (or of the ids given), in two
# processes, each case once. Run from the worktree root:
#   bash dev/fitcorpus/ref-all.sh <library> <log-dir> [ids...]
set -u
lib="$1"; logdir="$2"; shift 2
mkdir -p "$logdir"
if [ "$#" -gt 0 ]; then ids=("$@"); else
  ids=($(ls dev/fitcorpus/cases | sed 's/[.]R$//'))
fi
s1=(); s2=(); i=0
for id in "${ids[@]}"; do
  if [ $((i % 2)) -eq 0 ]; then s1+=("$id"); else s2+=("$id"); fi
  i=$((i + 1))
done
j1=$(IFS=,; echo "${s1[*]}"); j2=$(IFS=,; echo "${s2[*]}")
bash dev/fitcorpus/rscript.sh dev/fitcorpus/reference.R "$lib" "$j1" > "$logdir/shard1.log" 2>&1 &
p1=$!
if [ -n "$j2" ]; then
  bash dev/fitcorpus/rscript.sh dev/fitcorpus/reference.R "$lib" "$j2" > "$logdir/shard2.log" 2>&1 &
  p2=$!
  wait $p2
fi
wait $p1
echo "REF-ALL DONE ${#ids[@]} cases; settled $(cat "$logdir"/shard*.log | grep -c "| SETTLED |"); errors $(cat "$logdir"/shard*.log | grep -c "REFERENCE ERROR")"
