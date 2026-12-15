#!/usr/bin/env bash
# Lane startchk, the checks after causes A to E and the no-maximum rule.
# Two R processes at most.
#   1. roxygenise and install core into the lane library.
#   2. the cost: vignettes and examples with the check on and off
#      (dev/startchk-cost.R), the two modes side by side.
#   2b. the [JOIN] of the fit corpus (dev/startchk-drive-m4.sh).
#   3. R CMD build and check --as-cran of frmtmb in dev/startchk-check/,
#      alone; then the tarball's frmtmb_control.Rd is grepped for COSTMED.
#   4. OpenBLAS 0.3.26 and 0.3.32 (LAPACK too) copies of R, the start
#      check's and the certificate's test files under each.
#   5. Every test file of core and the eight extensions, one per process,
#      two at a time.
#   6. Each package's suite in one session (forward order), two at a time.
# Run from the worktree root:  bash dev/startchk-drive4.sh
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
O=dev/startchk-out
T=$O/tests4
mkdir -p $T
LANE=C:/Users/adf44/source/r/wt-startchk-lib
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
echo "START $(date +%T)"
bash dev/startchk-install.sh > $O/install11.log 2>&1
echo "INSTALL $(tail -n 1 $O/install11.log) $(date +%T)"
bash dev/fitcorpus/rscript.sh dev/startchk-cost.R on $O/cost-on.tsv > $O/cost-on.log 2>&1 &
bash dev/fitcorpus/rscript.sh dev/startchk-cost.R off $O/cost-off.tsv > $O/cost-off.log 2>&1 &
wait
echo "COST $(tail -n 1 $O/cost-on.log) / $(tail -n 1 $O/cost-off.log) $(date +%T)"
bash dev/startchk-drive-m4.sh > $O/drive-m4.log 2>&1
echo "JOIN $(tail -n 1 $O/drive-m4.log) $(date +%T)"
bash dev/startchk-check.sh frmtmb > $O/check4.log 2>&1
echo "CHECK $(grep -h '^Status' dev/startchk-check/frmtmb/check.log | tr '\n' ' ') $(date +%T)"
tgz=$(ls -t dev/startchk-check/frmtmb/frmtmb_*.tar.gz | head -1)
echo "COSTMED $(tar -xzOf $tgz frmtmb/man/frmtmb_control.Rd | grep -c COSTMED) in $tgz"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $O/openblas4-$v-build.log 2>&1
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
NOT_CRAN=true FRMTMB_RELLIB=$LANE bash dev/startchk-run-par.sh files4 $T/jobs.txt 2 > $T/files-driver.log 2>&1
echo "FILES $(tail -n 1 $O/tests/files4.log) $(date +%T)"
NOT_CRAN=true FRMTMB_RELLIB=$LANE bash dev/startchk-run-sessions.sh session4 2 > $T/session-driver.log 2>&1
echo "SESSIONS $(tail -n 1 $O/tests/session4.log) $(date +%T)"
echo "STARTCHK DRIVE4 DONE $(date +%T)"
