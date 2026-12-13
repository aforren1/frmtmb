#!/usr/bin/env bash
# Lane dstarts, phase 1b: the one detached driver. Two R processes at a
# time, one process per case, in four steps:
#   J  the join: every case of the corpus, every draw, the 54 paths traced
#   P  the plan of the decide runs, from the join
#   D  the decide runs (a path switched off), the planned draws
#   Y  the policy runs: every DEFECT case draws 0-4, every NOREPRO case
#      draw 0, 40 CONTROL cases (set.seed(20261210)) draw 0
#   S  the summary (dev/dstarts-1b-summ.R)
# Run from the worktree root:
#   nohup bash dev/dstarts-1b-drive.sh dev/dstarts-1b-out > dev/dstarts-1b-drive.log 2>&1 &
# The last line of the log is "DRIVER DONE ...".
set -u
out="$1"
mkdir -p "$out/logs"
rs="bash dev/dstarts-1b-rs.sh"
cases=$(ls dev/dstarts-corpus-out/fitcorpus/cases | sed 's/[.]R$//')
echo "J start $(date +%T) $(echo "$cases" | wc -l) cases"
echo "$cases" | xargs -P 2 -I{} bash -c \
  "$rs dev/dstarts-1b-join.R '$out' {} > '$out/logs/join-{}.log' 2>&1"
echo "J done $(date +%T) $(ls "$out/join" | wc -l) case files"
$rs dev/dstarts-1b-plan.R "$out" > "$out/logs/plan.log" 2>&1
echo "P done $(date +%T) $(tail -n 1 "$out/logs/plan.log")"
dcases=$(tail -n +2 "$out/decide-plan.tsv" | cut -f1 | sort -u)
echo "$dcases" | xargs -P 2 -I{} bash -c \
  "$rs dev/dstarts-1b-decide.R '$out' {} > '$out/logs/decide-{}.log' 2>&1"
echo "D done $(date +%T) $(ls "$out/decide" | wc -l) case files"
$rs dev/dstarts-1b-ysample.R "$out" > "$out/logs/ysample.log" 2>&1
tail -n +2 "$out/policy-plan.tsv" | xargs -P 2 -L 1 bash -c \
  "$rs dev/dstarts-1b-policy.R '$out' \$0 \$1 > '$out/logs/policy-'\$0'.log' 2>&1"
echo "Y done $(date +%T) $(ls "$out/policy" | wc -l) case files"
$rs dev/dstarts-1b-summ.R "$out" > "$out/logs/summ.log" 2>&1
echo "S done $(date +%T) $(tail -n 1 "$out/logs/summ.log")"
echo "DRIVER DONE $(date +%T)"
