#!/usr/bin/env bash
# Lane smallsilent: run the lane's changed test files one per process
# under an OpenBLAS copy of R built by dev/ciharden-openblas.sh.
#   bash dev/smallsilent-ob-run.sh <Rob dir name> <out tag>
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-smallsilent
RS="$WT/dev/ciharden-out/$1/bin/Rscript.exe"
export OPENBLAS_NUM_THREADS=4
for f in test-families-extreme.R test-ce-levels.R test-confint-anova.R \
         test-cdfs.R test-families.R test-cens-lccdf.R test-family-fitend.R; do
  "$RS" "$WT/dev/smallsilent-runtest.R" lane frmtmb \
    "$WT/tests/testthat/$f" > "$WT/dev/smallsilent-out/ob-$2-$f.txt" 2>&1
  grep -h -E "RESULT|FAILED" "$WT/dev/smallsilent-out/ob-$2-$f.txt"
done
"$RS" "$WT/dev/smallsilent-ce-perturb.R" lane > "$WT/dev/smallsilent-out/ob-$2-perturb.txt" 2>&1
grep -h -E "^A_|^B_|WARNINGS" "$WT/dev/smallsilent-out/ob-$2-perturb.txt"
echo "OBRUN done"
