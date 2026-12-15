#!/usr/bin/env bash
# The ord_degenerate fits: arm A and B on rellib-r31 per test file, then
# the 0.88.0 replay. One R process at a time. Final line "ORDEG DONE".
cd /c/Users/adf44/source/r/frmtmb-wt-runoff || exit 1
export NOT_CRAN=true
O=dev/runoff-ordeg
mkdir -p $O
for spec in frmtmb:tests/testthat/test-mixture-starts.R \
  frmtmb:tests/testthat/test-ordinal-mixture.R \
  frmtmb:tests/testthat/test-family-fitend.R \
  frmtmb:tests/testthat/test-cert-flat.R \
  frmtmb:tests/testthat/test-linpred-layers.R \
  frmtmb:tests/testthat/test-optima.R \
  frmtmb.sample:extensions/frmtmb.sample/tests/testthat/test-ordinal-mixture-draws.R; do
  pkg=${spec%%:*}; f=${spec#*:}; b=$(basename "$f" .R)
  for arm in ${ARMS:-A B}; do
    bash dev/fitcorpus/rscript.sh dev/runoff-ordeg.R $arm $pkg "$f" "$O/$arm-$b" > "$O/$arm-$b.log" 2>&1
    echo "$arm $b rc=$? $(grep -E '^RESULT|^TAGS' "$O/$arm-$b.log" | tr '\n' ' ')"
  done
done
bash dev/fitcorpus/rscript.sh dev/runoff-ordeg088.R $O/A-*.rds > $O/r088.log 2>&1
echo "088 rc=$? $(grep -c '^FIT088' $O/r088.log) fits"
echo "ORDEG DONE"
