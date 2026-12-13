#!/usr/bin/env bash
# Lane dcorpus: the 0.88.0 baseline. Runs every case on rellib-r29 (two
# processes, one per case), summarizes, copies results.tsv to
# dev/fitcorpus/data/baseline-088.tsv, runs the trace check on 10 cases
# and picks the quick subset from the baseline. Final line: BASELINE DONE.
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
LIB=C:/Users/adf44/source/r/rellib-r29
OUT=dev/dcorpus-out/base088
date
bash dev/fitcorpus/run-all.sh "$LIB" "$OUT" all 1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/summarize.R "$OUT" > "$OUT/summarize.log" 2>&1
cp "$OUT/results.tsv" dev/fitcorpus/data/baseline-088.tsv
date
bash dev/fitcorpus/rscript.sh dev/fitcorpus/trace-check.R "$LIB" \
  c-gau-sleep-slope,c-poi-ri-a,c-cum-ri-a,c-gau-rs-a,c-ext-surv-rp-bc-df3,c-ext-eam-wiener,d-gp-hsgp-sigz,d-sep-linear-prior,d-slope-facyear,d-nl-pole-ownside \
  > "$OUT/trace-check.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/pick-quick.R "$OUT" > "$OUT/pick-quick.log" 2>&1
date
echo "BASELINE DONE rows=$(($(wc -l < "$OUT/results.tsv") - 1)) $(tail -n 1 "$OUT/trace-check.log") $(tail -n 1 "$OUT/pick-quick.log")"
