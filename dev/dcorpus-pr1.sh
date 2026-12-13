#!/usr/bin/env bash
# Lane dcorpus, punch round 1: every reference again (route B without the
# fit's own starts, glmmTMB's theta SEs, the twin and the new cases), the
# boundary test, the settle rules, the baseline over every case, its
# summary, the quick pick and two quick passes compared. Writes its own
# PID to dev/dcorpus-pr1.pid. Final line: PR1 DONE.
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
echo $$ > dev/dcorpus-pr1.pid
LIB=C:/Users/adf44/source/r/rellib-r29
OUT=dev/dcorpus-out/base088
date
mkdir -p dev/dcorpus-oldrefs2-out
mv dev/fitcorpus/data/refs/* dev/dcorpus-oldrefs2-out/ 2>/dev/null
bash dev/fitcorpus/ref-all.sh "$LIB" dev/dcorpus-ref2-out > dev/dcorpus-ref2-all.log 2>&1
date
bash dev/fitcorpus/rscript.sh dev/fitcorpus/boundary.R "$LIB" all > dev/dcorpus-ref2-out/boundary.log 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/settle.R > dev/dcorpus-ref2-out/settle.log 2>&1
date
rm -rf dev/dcorpus-out/base088-v2; mv "$OUT" dev/dcorpus-out/base088-v2 2>/dev/null
bash dev/fitcorpus/run-all.sh "$LIB" "$OUT" all 1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/summarize.R "$OUT" > "$OUT/summarize.log" 2>&1
cp "$OUT/results.tsv" dev/fitcorpus/data/baseline-088.tsv
bash dev/fitcorpus/rscript.sh dev/fitcorpus/pick-quick.R "$OUT" > "$OUT/pick-quick.log" 2>&1
date
for q in quick-a quick-b; do
  rm -rf "dev/dcorpus-out/$q"
  bash dev/fitcorpus/run-all.sh "$LIB" "dev/dcorpus-out/$q" quick 1
done
bash dev/fitcorpus/rscript.sh dev/fitcorpus/compare-runs.R "$OUT" dev/dcorpus-out/quick-a > dev/dcorpus-out/compare-base-qa.log 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/compare-runs.R dev/dcorpus-out/quick-a dev/dcorpus-out/quick-b > dev/dcorpus-out/compare-qa-qb.log 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/build-defects.R > dev/dcorpus-out/build-defects.log 2>&1
date
echo "PR1 DONE $(tail -n 1 dev/dcorpus-ref2-all.log) | $(tail -n 1 dev/dcorpus-ref2-out/settle.log) | rows=$(($(wc -l < "$OUT/results.tsv") - 1)) | $(tail -n 1 "$OUT/pick-quick.log") | $(tail -n 1 dev/dcorpus-out/compare-base-qa.log) | $(tail -n 1 dev/dcorpus-out/compare-qa-qb.log)"
