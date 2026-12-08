#!/usr/bin/env bash
# The fix round's pass, one step after another, at most two R processes:
# the changed test files on the reference BLAS and on OpenBLAS 0.3.26 and
# 0.3.32 with LAPACK (with the alias rounding sweep), the frmtmb.eam and
# frmtmb.learn suites one file per process, R CMD check --as-cran of the
# three changed packages, and every suite in one session three ways.
# Ends with the line "FIX DONE".
#   nohup bash dev/silent3-fix.sh > dev/silent3-fix.log 2>&1 &
cd "$(dirname "$0")/.." || exit 1
W="$(pwd)"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-silent3-lib;C:/Users/adf44/source/r/rellib-r27"
echo "FIX start $(date +%T)"
echo "== reference BLAS $(date +%T)"
bash dev/silent3-par.sh fixref dev/silent3-jobs-fix.txt 2
for v in 0.3.26 0.3.32; do
  echo "== openblas $v $(date +%T)"
  if bash dev/ciharden-openblas.sh "$v" lapack > "dev/silent3-ob$v-build.log" 2>&1; then
    SILENT3_RS="$W/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe" \
      bash dev/silent3-par.sh "fixob$v" dev/silent3-jobs-fix.txt 2
    "$W/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe" \
      dev/silent3-alias-perturb.R > "dev/silent3-alias-perturb-ob$v.log" 2>&1
    tail -1 "dev/silent3-alias-perturb-ob$v.log"
  else
    echo "OPENBLAS $v BUILD FAILED"; tail -5 "dev/silent3-ob$v-build.log"
  fi
done
rm -rf dev/ciharden-out
echo "== eam and learn suites $(date +%T)"
: > dev/silent3-jobs-ext.txt
for e in eam learn; do
  for f in extensions/frmtmb.$e/tests/testthat/test-*.R; do
    echo "frmtmb.$e $f" >> dev/silent3-jobs-ext.txt
  done
done
bash dev/silent3-par.sh fixext dev/silent3-jobs-ext.txt 2
echo "== check $(date +%T)"
find . -path ./dev -prune -o \( -name "Rplots.pdf" -o -name "testthat-problems.rds" \) -print -exec rm -f {} +
bash dev/silent3-check.sh frmtmb frmtmb.eam frmtmb.learn
for p in frmtmb frmtmb.eam frmtmb.learn; do
  rm -rf "dev/silent3-check/$p/"*.Rcheck "dev/silent3-check/$p/"*.tar.gz
done
echo "== sessions $(date +%T)"
bash dev/silent3-sessions.sh fixsessions 2
echo "FIX DONE $(date +%T)"
