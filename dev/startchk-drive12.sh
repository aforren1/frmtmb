#!/usr/bin/env bash
# Lane startchk: the rest of drive11 after its suite tracer was rerun with
# an absolute output path: wait for join-m8 and the tracer, rerun
# test-bcm-mpt (its pin is back), then R CMD check alone, COSTMED, and
# score-m8, m7m8 and the cap read.
# Run from the worktree root:  bash dev/startchk-drive12.sh
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
O=dev/startchk-out
P=$O/p16
LANE=C:/Users/adf44/source/r/wt-startchk-lib
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
J=$O/join-m8
echo "START $(date +%T)"
until [ -s $J/logs/bind.log ] && grep -q "SUITE DISAGREE DONE\|Execution halted" $O/suite-disagree.log 2>/dev/null; do sleep 60; done
echo "SUITE $(grep -a '^files' $O/suite-disagree.log) rows $(($(grep -c '' $O/suite-disagree.tsv) - 1)) $(date +%T)"
echo "JOIN $(tail -n 1 $J/logs/bind.log) $(date +%T)"
NOT_CRAN=true FRMTMB_RELLIB=$LANE bash dev/fitcorpus/rscript.sh dev/startchk-run-tests.R frmtmb tests/testthat/test-bcm-mpt.R > $P/test2-bcm-mpt.log 2>&1
echo "TEST $(grep -h '^RESULT' $P/test2-bcm-mpt.log) $(date +%T)"
rm -f Rplots.pdf
bash dev/startchk-check.sh frmtmb > $O/check9.log 2>&1
echo "CHECK $(grep -h '^Status' dev/startchk-check/frmtmb/check.log | tr '\n' ' ') $(grep -h 'FAIL [0-9]* | WARN' dev/startchk-check/frmtmb/frmtmb.Rcheck/tests/testthat.Rout* | tail -n 1) $(date +%T)"
tgz=$(ls -t dev/startchk-check/frmtmb/frmtmb_*.tar.gz | head -1)
echo "COSTMED $(tar -xzOf $tgz frmtmb/man/frmtmb_control.Rd | grep -c COSTMED) in $tgz $(ls -l --time-style=+%T $tgz | awk '{print $6}')"
bash dev/fitcorpus/rscript.sh dev/startchk-score.R $J $O/join-base $O/timing2 > $O/score-m8.log 2>&1
bash dev/fitcorpus/rscript.sh dev/startchk-cap.R $J > $O/cap-m8.log 2>&1
bash dev/fitcorpus/rscript.sh dev/startchk-score3.R $J $O/join-m7 > $O/score3-m8-m7.log 2>&1
bash dev/startchk-mdiff.sh $O/join-m7 $J > $O/m7m8.log 2>&1
echo "SCORE $(grep -h '^this build' $O/score-m8.log | head -1) | m7m8 $(tail -n 1 $O/m7m8.log) $(date +%T)"
echo "STARTCHK DRIVE12 DONE $(date +%T)"
