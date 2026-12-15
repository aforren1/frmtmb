#!/usr/bin/env bash
# Lane startchk, the checks of the final build. Two R processes at most.
#   1. frmtmb.survival (changed) installed into the lane library.
#   2. R CMD build and check --as-cran of frmtmb and frmtmb.survival, in
#      dev/startchk-check/ (one at a time).
#   3. OpenBLAS 0.3.26 and 0.3.32 (LAPACK too) copies of R, and the start
#      check's and the certificate's test files under each.
#   4. Every test file of core and the eight extensions, one per process,
#      two at a time.
#   5. Each package's suite in one session (forward order), two at a time.
# Run from the worktree root:  bash dev/startchk-drive3.sh
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
WT=$(pwd)
O=dev/startchk-out
T=$O/tests
mkdir -p $T
LANE=C:/Users/adf44/source/r/wt-startchk-lib
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
echo "START $(date +%T)"
R_LIBS="$LANE;C:/Users/adf44/source/r/rellib-r31;C:/Users/adf44/AppData/Local/R/win-library/4.6" \
  "$R" CMD INSTALL --library=$LANE --no-multiarch extensions/frmtmb.survival \
  > $O/install-survival.log 2>&1
echo "SURVIVAL $(tail -n 1 $O/install-survival.log) $(date +%T)"
bash dev/startchk-check.sh frmtmb frmtmb.survival > $O/check.log 2>&1
echo "CHECK $(grep -h '^Status' dev/startchk-check/*/check.log | tr '\n' ' ') $(date +%T)"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $O/openblas-$v-build.log 2>&1
  X=dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe
  for f in cert-starts cert; do
    NOT_CRAN=true FRMTMB_RELLIB=$LANE "$X" dev/startchk-run-tests.R frmtmb \
      tests/testthat/test-$f.R > $T/openblas-$v-$f.log 2>&1 &
  done
  wait
  echo "OPENBLAS $v $(grep -h '^RESULT' $T/openblas-$v-*.log | tr '\n' ' ') $(date +%T)"
done
: > $T/jobs.txt
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> $T/jobs.txt; done
for p in extensions/*; do
  for f in $p/tests/testthat/test-*.R; do
    echo "$(basename $p) $f" >> $T/jobs.txt
  done
done
NOT_CRAN=true FRMTMB_RELLIB=$LANE bash dev/startchk-run-par.sh files $T/jobs.txt 2 > $T/files-driver.log 2>&1
echo "FILES $(tail -n 1 $T/files.log) $(date +%T)"
NOT_CRAN=true FRMTMB_RELLIB=$LANE bash dev/startchk-run-sessions.sh session 2 > $T/session-driver.log 2>&1
echo "SESSIONS $(tail -n 1 $T/session.log) $(date +%T)"
echo "STARTCHK DRIVE3 DONE $(date +%T)"
