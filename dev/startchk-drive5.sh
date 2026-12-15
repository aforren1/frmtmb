#!/usr/bin/env bash
# Lane startchk: drive4's remaining steps, after main asked for the cost
# per fit and the gp() moves first. drive4 was stopped during its [JOIN];
# the [JOIN] (dev/startchk-drive-m4.sh) runs on and this waits for it.
# Two R processes at most.
#   1. wait for the [JOIN] to end.
#   2. dev/startchk-cost2.R on case-studies.Rmd beside dev/startchk-probe15.R
#      (test-gp-start.R); then dev/startchk-cost2.R on habit.Rmd alone.
#   3. R CMD build and check --as-cran of frmtmb, alone; the tarball's
#      frmtmb_control.Rd grepped for COSTMED.
#   4. OpenBLAS 0.3.26 and 0.3.32, the start check's and the
#      certificate's test files.
#   5. Every test file of core and the eight extensions, two at a time.
#   6. Each package's suite in one session, two at a time.
# Run from the worktree root:  bash dev/startchk-drive5.sh
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
O=dev/startchk-out
T=$O/tests4
mkdir -p $T
LANE=C:/Users/adf44/source/r/wt-startchk-lib
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
echo "START $(date +%T)"
until grep -q "STARTCHK DRIVE-M4 DONE" $O/drive-m4.log; do sleep 30; done
echo "JOIN $(tail -n 1 $O/drive-m4.log) $(date +%T)"
bash dev/fitcorpus/rscript.sh dev/startchk-cost2.R case-studies.Rmd > $O/cost2-case-studies.log 2>&1 &
bash dev/fitcorpus/rscript.sh dev/startchk-probe15.R test-gp-start.R > $O/probe15.log 2>&1 &
wait
echo "COST2 case-studies $(tail -n 1 $O/cost2-case-studies.log); PROBE15 $(tail -n 1 $O/probe15.log) $(date +%T)"
bash dev/fitcorpus/rscript.sh dev/startchk-cost2.R habit.Rmd > $O/cost2-habit.log 2>&1
echo "COST2 habit $(tail -n 1 $O/cost2-habit.log) $(date +%T)"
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
echo "STARTCHK DRIVE5 DONE $(date +%T)"
