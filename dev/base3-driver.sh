#!/usr/bin/env bash
# Lane base3's one detached driver (round R2). At most two R processes.
# 1. The full corpus (copy dev/base3-corpus) on rellib-r31 alone.
# 2. summarize.R; compare-runs.R against baseline-088.
# 3. The cases whose outcome differs on any draw, refit on frmtmb 0.88.0
#    (bb39de74, in the lane library) over rellib-r31's RTMB 3.0.
#   bash dev/base3-driver.sh > dev/base3-out/driver.log 2>&1
# Run from the worktree root. Last line: "BASE3 DRIVER DONE <time>".
set -u
r31=C:/Users/adf44/source/r/rellib-r31
l88="C:/Users/adf44/source/r/wt-base3-lib;$r31"
o=dev/base3-out
rs="bash dev/base3-corpus/rscript.sh"
echo "BASE3 DRIVER START $(date '+%F %T') pid $$"
echo "== 1 full corpus on rellib-r31 $(date +%T)"
bash dev/base3-corpus/run-all.sh "$r31" $o/r31 all
echo "== 2 summarize $(date +%T)"
$rs dev/base3-corpus/summarize.R $o/r31 > $o/r31-summarize.log 2>&1
tail -n 2 $o/r31-summarize.log
mkdir -p $o/base088
cp dev/fitcorpus/data/baseline-088.tsv $o/base088/results.tsv
$rs dev/base3-corpus/compare-runs.R $o/base088 $o/r31 > $o/compare-088-r31.log 2>&1
tail -n 1 $o/compare-088-r31.log
$rs dev/base3-diffids.R $o/base088/results.tsv $o/r31/results.tsv $o/diff-ids.lst > $o/diffids.log 2>&1
tail -n 1 $o/diffids.log
ids=$(tr -d '\r' < $o/diff-ids.lst | paste -sd, -)
if [ -n "$ids" ]; then
  echo "== 3 frmtmb 0.88.0 on RTMB 3.0, differing cases $(date +%T): $ids"
  bash dev/base3-corpus/run-all.sh "$l88" $o/r88on31 "$ids"
  $rs dev/base3-corpus/compare-runs.R $o/base088 $o/r88on31 > $o/compare-088-r88on31.log 2>&1
  tail -n 1 $o/compare-088-r88on31.log
  $rs dev/base3-corpus/compare-runs.R $o/r88on31 $o/r31 > $o/compare-r88on31-r31.log 2>&1
  tail -n 1 $o/compare-r88on31-r31.log
fi
echo "BASE3 DRIVER DONE $(date '+%F %T')"
