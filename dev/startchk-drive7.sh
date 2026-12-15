#!/usr/bin/env bash
# Lane startchk: the early-stop measurement main asked for, on install13
# (each start's end value in the evidence; no behavior change). Two R
# processes at most.
#   1. install13, alone.
#   2. test-cert-starts.R beside dev/startchk-probe18.R (the habit
#      vignette's first fits, with their warnings).
#   3. R CMD check --as-cran, alone; COSTMED in the new tarball.
#   4. join-m6 (dev/startchk-drive-m6.sh); its outcomes, warnings and
#      levels against join-m5 (dev/startchk-m5m6.sh).
#   5. cost2 on case-studies and habit, side by side (end values now).
#   6. dev/startchk-levers2.R plan; the replays; the score.
# Run from the worktree root:  bash dev/startchk-drive7.sh
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
O=dev/startchk-out
LANE=C:/Users/adf44/source/r/wt-startchk-lib
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
echo "START $(date +%T)"
bash dev/startchk-install.sh > $O/install13.log 2>&1
echo "INSTALL $(tail -n 1 $O/install13.log) $(date +%T)"
NOT_CRAN=true FRMTMB_RELLIB=$LANE bash dev/fitcorpus/rscript.sh dev/startchk-run-tests.R frmtmb tests/testthat/test-cert-starts.R > $O/p13/r3-test-cert-starts.log 2>&1 &
bash dev/fitcorpus/rscript.sh dev/startchk-probe18.R > $O/probe18.log 2>&1 &
wait
echo "TEST $(grep -h '^RESULT' $O/p13/r3-test-cert-starts.log) PROBE18 $(tail -n 1 $O/probe18.log) $(date +%T)"
for f in gp-start fit-restart; do
  NOT_CRAN=true FRMTMB_RELLIB=$LANE bash dev/fitcorpus/rscript.sh dev/startchk-run-tests.R frmtmb tests/testthat/test-$f.R > $O/p13/r3-test-$f.log 2>&1 &
done
wait
echo "TEST2 $(grep -h '^RESULT' $O/p13/r3-test-gp-start.log $O/p13/r3-test-fit-restart.log | tr '\n' ' ') $(date +%T)"
NOT_CRAN=true FRMTMB_RELLIB=$LANE bash dev/fitcorpus/rscript.sh dev/startchk-run-tests.R frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-mo-simplex-draws.R > $O/p13/r3-test-mo-simplex-draws.log 2>&1 &
bash dev/fitcorpus/rscript.sh dev/startchk-probe19.R > $O/probe19.log 2>&1 &
wait
echo "PROBE19 $(tail -n 1 $O/probe19.log) MOSIMPLEX $(grep -h '^RESULT' $O/p13/r3-test-mo-simplex-draws.log) $(date +%T)"
# a plot device of a probe or test left in the root stops the build
rm -f Rplots.pdf
bash dev/startchk-check.sh frmtmb > $O/check5.log 2>&1
echo "CHECK $(grep -h '^Status' dev/startchk-check/frmtmb/check.log | tr '\n' ' ') $(tail -n 1 $O/check5.log) $(date +%T)"
tgz=$(ls -t dev/startchk-check/frmtmb/frmtmb_*.tar.gz | head -1)
echo "COSTMED $(tar -xzOf $tgz frmtmb/man/frmtmb_control.Rd | grep -c COSTMED) in $tgz $(ls -l --time-style=+%T $tgz | awk '{print $6}')"
bash dev/startchk-drive-m6.sh > $O/drive-m6.log 2>&1
echo "JOIN $(tail -n 1 $O/drive-m6.log) $(date +%T)"
bash dev/startchk-m5m6.sh > $O/m5m6.log 2>&1
echo "M5M6 $(tail -n 1 $O/m5m6.log)"
for v in case-studies habit; do
  [ -f $O/cost2-$v.checks ] && mv $O/cost2-$v.checks $O/cost2-$v.checks-install12
done
bash dev/fitcorpus/rscript.sh dev/startchk-cost2.R case-studies.Rmd > $O/cost2-case-studies.log 2>&1 &
bash dev/fitcorpus/rscript.sh dev/startchk-cost2.R habit.Rmd > $O/cost2-habit.log 2>&1 &
wait
echo "COST2 $(tail -n 1 $O/cost2-case-studies.log) / $(tail -n 1 $O/cost2-habit.log) $(date +%T)"
bash dev/fitcorpus/rscript.sh dev/startchk-levers2.R plan $O/join-m6 $O/levers2-plan.tsv > $O/levers2-plan.log 2>&1
echo "PLAN $(tail -n 1 $O/levers2-plan.log) $(date +%T)"
bash dev/startchk-levers2-replay.sh $O/levers2-plan.tsv $O/lev > $O/levers2-replay.log 2>&1
echo "REPLAY $(tail -n 1 $O/levers2-replay.log)"
bash dev/fitcorpus/rscript.sh dev/startchk-levers2.R score $O/join-m6 $O/levers2-plan.tsv $O/lev $O/join-m5 $O/cost2-case-studies.checks $O/cost2-habit.checks > $O/levers2-score.log 2>&1
echo "SCORE $(tail -n 1 $O/levers2-score.log) $(date +%T)"
echo "STARTCHK DRIVE7 DONE $(date +%T)"
