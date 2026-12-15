#!/usr/bin/env bash
# Lane certlow, seventh driver (narrow check: no key for Student-t or
# another package's blocks in re_alias_pairs()), on the lane build:
#   P. dev/certlow-p10.R, re_alias_null() on the reviewer's 32 prediction
#      fixtures against rellib-r31 (dev/certlow-rev-out2/p10-base.rds);
#   R. the reference BLAS: test-cert-flat, test-cert,
#      test-se-lost-re-predict, test-se-tier, test-ordinal-disc-thres;
#   B. test-cert-flat under OpenBLAS 0.3.26 and 0.3.32 (R copies rebuilt,
#      then removed).
# Two R processes at a time. Log: dev/certlow-driver7.log. Last line:
# "CERTLOW-DRIVER7 DONE <time>".
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-certlow
stage() { echo "== $* $(date +%T)"; }
res() {
  for t in "$@"; do
    echo "$(basename "$t" .txt): $(grep -a "^RESULT" "$t" | tail -1)"
    grep -a "^DETAIL" "$t" | grep -v "DETAIL SKIP" | cut -c1-300
  done
}
mkdir -p dev/certlow-t7; rm -f dev/certlow-t7/*.txt
stage "P and R: p10 and five files, reference BLAS"
( bash dev/fitcorpus/rscript.sh dev/certlow-p10.R lane < /dev/null > dev/certlow-p10-lane.log 2>&1 ) &
for f in test-cert-flat test-cert test-se-lost-re-predict test-se-tier test-ordinal-disc-thres; do
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
  ( bash dev/certlow-one.sh after frmtmb "tests/testthat/$f.R" < /dev/null > "dev/certlow-t7/ref--$f.txt" 2>&1 ) &
done
wait
grep -a "^compare\|CERTLOW-P10" dev/certlow-p10-lane.log
grep -a "^student" dev/certlow-p10-lane.log | cut -c1-260
res dev/certlow-t7/ref--*.txt
stage "B: OpenBLAS copies of R"
for v in 0.3.26 0.3.32; do
  [ -x "dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe" ] ||
    bash dev/ciharden-openblas.sh "$v" lapack > "dev/certlow-rob-build-$v.log" 2>&1 ||
    echo "OPENBLAS $v BUILD FAILED: $(tail -3 "dev/certlow-rob-build-$v.log")"
done
stage "B: test-cert-flat under OpenBLAS 0.3.26 and 0.3.32"
( bash dev/certlow-one-ob.sh 0.3.26 frmtmb tests/testthat/test-cert-flat.R < /dev/null > dev/certlow-t7/ob26--test-cert-flat.txt 2>&1 ) &
( bash dev/certlow-one-ob.sh 0.3.32 frmtmb tests/testthat/test-cert-flat.R < /dev/null > dev/certlow-t7/ob32--test-cert-flat.txt 2>&1 ) &
wait
res dev/certlow-t7/ob*.txt
rm -rf dev/ciharden-out && echo "dev/ciharden-out removed"
echo "CERTLOW-DRIVER7 DONE $(date +%T)"
