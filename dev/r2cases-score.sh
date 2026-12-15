#!/usr/bin/env bash
# Lane r2cases, part 1: scores the new cases on rellib-r31 (every ulp draw,
# traced as the baseline is), summarizes the run, runs the smooth_sd_refit
# on/off script, and writes the class table after the new controls. Two R
# processes at most (run-all.sh's two, then one at a time).
#   bash dev/r2cases-score.sh
# Run from the worktree root. Last line: "R2CASES SCORE DONE ...".
set -u
LIB="C:/Users/adf44/source/r/rellib-r31"
IDS=$(cat dev/r2cases-ids.txt)
OUT=dev/r2cases-out/base
mkdir -p "$OUT"
bash dev/fitcorpus/run-all.sh "$LIB" "$OUT" "$IDS" 1 > dev/r2cases-score-runall.txt 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/summarize.R "$OUT" > "$OUT/summarize.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/r2cases-smoothsd.R "$LIB" dev/r2cases-out/smoothsd > dev/r2cases-smoothsd.log 2>&1
bash dev/fitcorpus/rscript.sh dev/r2cases-classes.R "$LIB" dev/r2cases-classes-after.tsv CONTROL > dev/r2cases-classes-after.log 2>&1
echo "R2CASES SCORE DONE $(tail -n 1 dev/r2cases-score-runall.txt); $(tail -n 1 dev/r2cases-smoothsd.log); $(tail -n 1 dev/r2cases-classes-after.log)"
