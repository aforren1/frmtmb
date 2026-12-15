#!/usr/bin/env bash
# Lane certlow, third driver: the test files changed for item 6 (and the
# item 5 matchers missed), on the lane build under the reference BLAS and
# OpenBLAS 0.3.26 and 0.3.32, then R CMD check --as-cran of frmtmb.
# Two R processes at a time. Log: dev/certlow-driver3.log. Last line:
# "CERTLOW-DRIVER3 DONE <time>".
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-certlow
: "${TMP:?TMP is unset}"
stage() { echo "== $* $(date +%T)"; }
F=(tests/testthat/test-cert-flat.R tests/testthat/test-cert.R
   tests/testthat/test-se-check.R tests/testthat/test-nl.R
   tests/testthat/test-se-limit.R)
mkdir -p dev/certlow-t3
stage "reference BLAS"
for f in "${F[@]}"; do
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
  ( bash dev/certlow-one.sh after frmtmb "$f" > "dev/certlow-t3/ref--$(basename "$f" .R).txt" 2>&1 ) &
done
wait
stage "OpenBLAS 0.3.26 and 0.3.32"
for f in tests/testthat/test-cert-flat.R tests/testthat/test-cert.R \
         tests/testthat/test-se-check.R tests/testthat/test-se-limit.R; do
  ( bash dev/certlow-one-ob.sh 0.3.26 frmtmb "$f" > "dev/certlow-t3/ob26--$(basename "$f" .R).txt" 2>&1 ) &
  ( bash dev/certlow-one-ob.sh 0.3.32 frmtmb "$f" > "dev/certlow-t3/ob32--$(basename "$f" .R).txt" 2>&1 ) &
  wait
done
for t in dev/certlow-t3/*.txt; do
  echo "$(basename "$t" .txt): $(grep -a "^RESULT" "$t" | tail -1)"
  grep -a "^DETAIL" "$t" | cut -c1-300
done
stage "R CMD check --as-cran frmtmb"
bash dev/certlow-check.sh frmtmb
echo "CERTLOW-DRIVER3 DONE $(date +%T)"
