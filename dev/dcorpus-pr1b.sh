#!/usr/bin/env bash
# Lane dcorpus, punch round 1b: the references the glmmTMB route's
# zero-length theta name broke (every GLM control and d-nb-plateau-start25)
# and d-nl-pole-reslope's new exact-marginal route; then the boundary test,
# settle, those cases' baseline rows, the summary, the baseline copy, the
# quick pick and passes. Final line: PR1B DONE.
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
echo $$ > dev/dcorpus-pr1b.pid
LIB=C:/Users/adf44/source/r/rellib-r29
OUT=dev/dcorpus-out/base088
date
bash dev/fitcorpus/ref-all.sh "$LIB" dev/dcorpus-ref3-out c-bb-glm-a c-ber-glm-a c-ber-glm-b c-beta-glm-a c-beta-glm-b c-bin-glm-a c-bin-glm-b c-gam-glm-a c-gam-glm-b c-gau-glm-a c-gau-glm-b c-gausig-glm-a c-hup-glm-a c-logn-glm-a c-nb-glm-a c-nb-glm-b c-poi-glm-a c-poi-glm-b c-zip-glm-a d-nb-plateau-start25  d-nl-pole-reslope > dev/dcorpus-ref3-all.log 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/boundary.R "$LIB" c-bb-glm-a,c-ber-glm-a,c-ber-glm-b,c-beta-glm-a,c-beta-glm-b,c-bin-glm-a,c-bin-glm-b,c-gam-glm-a,c-gam-glm-b,c-gau-glm-a,c-gau-glm-b,c-gausig-glm-a,c-hup-glm-a,c-logn-glm-a,c-nb-glm-a,c-nb-glm-b,c-poi-glm-a,c-poi-glm-b,c-zip-glm-a,d-nb-plateau-start25,d-nl-pole-reslope > dev/dcorpus-ref3-out/boundary.log 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/settle.R > dev/dcorpus-ref3-out/settle.log 2>&1
date
bash dev/fitcorpus/run-all.sh "$LIB" "$OUT" c-bb-glm-a,c-ber-glm-a,c-ber-glm-b,c-beta-glm-a,c-beta-glm-b,c-bin-glm-a,c-bin-glm-b,c-gam-glm-a,c-gam-glm-b,c-gau-glm-a,c-gau-glm-b,c-gausig-glm-a,c-hup-glm-a,c-logn-glm-a,c-nb-glm-a,c-nb-glm-b,c-poi-glm-a,c-poi-glm-b,c-zip-glm-a,d-nb-plateau-start25,d-nl-pole-reslope 1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/summarize.R "$OUT" > "$OUT/summarize.log" 2>&1
cp "$OUT/results.tsv" dev/fitcorpus/data/baseline-088.tsv
bash dev/fitcorpus/rscript.sh dev/fitcorpus/pick-quick.R "$OUT" > "$OUT/pick-quick.log" 2>&1
for q in quick-a quick-b; do
  rm -rf "dev/dcorpus-out/$q"
  bash dev/fitcorpus/run-all.sh "$LIB" "dev/dcorpus-out/$q" quick 1
done
bash dev/fitcorpus/rscript.sh dev/fitcorpus/compare-runs.R "$OUT" dev/dcorpus-out/quick-a > dev/dcorpus-out/compare-base-qa.log 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/compare-runs.R dev/dcorpus-out/quick-a dev/dcorpus-out/quick-b > dev/dcorpus-out/compare-qa-qb.log 2>&1
date
echo "PR1B DONE $(tail -n 1 dev/dcorpus-ref3-all.log) | $(tail -n 1 dev/dcorpus-ref3-out/settle.log) | rows=$(($(wc -l < "$OUT/results.tsv") - 1)) | $(tail -n 1 "$OUT/pick-quick.log") | $(tail -n 1 dev/dcorpus-out/compare-base-qa.log) | $(tail -n 1 dev/dcorpus-out/compare-qa-qb.log)"
