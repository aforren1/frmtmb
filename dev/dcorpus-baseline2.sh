#!/usr/bin/env bash
# Lane dcorpus: the 0.88.0 baseline, second pass (the per-parameter SE
# settlement and the per-draw package SEs). Runs every case on rellib-r29,
# summarizes, copies results.tsv to dev/fitcorpus/data/baseline-088.tsv,
# picks the quick subset, runs it twice and compares. Final line:
# BASELINE2 DONE.
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
LIB=C:/Users/adf44/source/r/rellib-r29
OUT=dev/dcorpus-out/base088
date
bash dev/fitcorpus/run-all.sh "$LIB" "$OUT" all 1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/summarize.R "$OUT" > "$OUT/summarize.log" 2>&1
cp "$OUT/results.tsv" dev/fitcorpus/data/baseline-088.tsv
bash dev/fitcorpus/rscript.sh dev/fitcorpus/pick-quick.R "$OUT" > "$OUT/pick-quick.log" 2>&1
date
for q in quick-a quick-b; do
  rm -rf "dev/dcorpus-out/$q"
  bash dev/fitcorpus/run-all.sh "$LIB" "dev/dcorpus-out/$q" quick 1
done
date
bash dev/fitcorpus/rscript.sh dev/fitcorpus/compare-runs.R "$OUT" dev/dcorpus-out/quick-a > dev/dcorpus-out/compare-base-qa.log 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/compare-runs.R dev/dcorpus-out/quick-a dev/dcorpus-out/quick-b > dev/dcorpus-out/compare-qa-qb.log 2>&1
date
echo "BASELINE2 DONE rows=$(($(wc -l < "$OUT/results.tsv") - 1)) $(tail -n 1 "$OUT/pick-quick.log") | $(tail -n 1 dev/dcorpus-out/compare-base-qa.log) | $(tail -n 1 dev/dcorpus-out/compare-qa-qb.log)"
