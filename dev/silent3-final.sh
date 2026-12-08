#!/usr/bin/env bash
# The lane's final pass, one step after another, at most two R processes
# at a time: the alias test's rounding sweep, the changed test files under
# OpenBLAS 0.3.26 and 0.3.32 with LAPACK, every suite one file per
# process, R CMD check --as-cran of the three changed packages, and every
# suite in one session three ways. Ends with the line "FINAL DONE".
#   nohup bash dev/silent3-final.sh > dev/silent3-final.log 2>&1 &
cd "$(dirname "$0")/.." || exit 1
W="$(pwd)"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-silent3-lib;C:/Users/adf44/source/r/rellib-r27"
echo "FINAL start $(date +%T)"

echo "== perturb $(date +%T)"
"$RS" dev/silent3-alias-perturb.R > dev/silent3-alias-perturb.log 2>&1
tail -1 dev/silent3-alias-perturb.log

for v in 0.3.26 0.3.32; do
  echo "== openblas $v $(date +%T)"
  if bash dev/ciharden-openblas.sh "$v" lapack > "dev/silent3-ob$v-build.log" 2>&1; then
    SILENT3_RS="$W/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe" \
      bash dev/silent3-par.sh "ob$v" dev/silent3-jobs-new.txt 2
    "$W/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe" \
      dev/silent3-alias-perturb.R > "dev/silent3-alias-perturb-ob$v.log" 2>&1
    tail -1 "dev/silent3-alias-perturb-ob$v.log"
  else
    echo "OPENBLAS $v BUILD FAILED"; tail -5 "dev/silent3-ob$v-build.log"
  fi
done

echo "== suites $(date +%T)"
# built from the test directories now, never from a stored list
: > dev/silent3-jobs-all.txt
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> dev/silent3-jobs-all.txt; done
for e in coupling eam latent learn ode sample spatial survival; do
  for f in extensions/frmtmb.$e/tests/testthat/test-*.R; do
    echo "frmtmb.$e $f" >> dev/silent3-jobs-all.txt
  done
done
bash dev/silent3-par.sh suite dev/silent3-jobs-all.txt 2

echo "== check $(date +%T)"
# leftovers of the runs above, which R CMD build would ship
find . -path ./dev -prune -o \( -name "Rplots.pdf" -o -name "testthat-problems.rds" \) -print -exec rm -f {} +
bash dev/silent3-check.sh frmtmb frmtmb.eam frmtmb.learn

echo "== sessions $(date +%T)"
bash dev/silent3-sessions.sh sessions 2
echo "FINAL DONE $(date +%T)"
