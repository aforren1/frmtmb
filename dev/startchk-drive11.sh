#!/usr/bin/env bash
# Lane startchk: the re-review punch list (R1 to R6) and fit_20 on install16.
#   1. install16, alone.
#   2. test-cert-starts and test-cert, then the other touched test files.
#   3. the suite under a tracer of starts_disagree (NOT_CRAN), beside the
#      habit vignette alone (cost2, its build time) and then join-m8 one
#      process at a time.
#   4. R CMD check alone; COSTMED.
#   5. score-m8, m7m8 and the cap read.
# Run from the worktree root:  bash dev/startchk-drive11.sh
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
O=dev/startchk-out
P=$O/p16
LANE=C:/Users/adf44/source/r/wt-startchk-lib
NEW="$LANE;C:/Users/adf44/source/r/rellib-r31"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
mkdir -p $P
echo "START $(date +%T)"
bash dev/startchk-install.sh > $O/install16.log 2>&1
echo "INSTALL $(tail -n 1 $O/install16.log) $(date +%T)"
t() { NOT_CRAN=true FRMTMB_RELLIB=$LANE bash dev/fitcorpus/rscript.sh dev/startchk-run-tests.R frmtmb tests/testthat/test-$1.R > $P/test-$1.log 2>&1; }
export -f t
export P LANE
t cert-starts & t cert & wait
echo "TEST $(grep -h '^RESULT' $P/test-cert-starts.log $P/test-cert.log | tr '\n' ' ') $(date +%T)"
printf '%s\n' gp-start se-conv brms-layout gp-ar-start bcm-mpt fit-restart conditions-census | xargs -P 2 -I{} bash -c 't {}'
echo "TESTS $(grep -h '^RESULT' $P/test-gp-start.log $P/test-se-conv.log $P/test-brms-layout.log $P/test-gp-ar-start.log $P/test-bcm-mpt.log $P/test-fit-restart.log $P/test-conditions-census.log | tr '\n' ' ') $(date +%T)"
bash dev/fitcorpus/rscript.sh dev/startchk-suite-disagree.R $O/suite-disagree.tsv > $O/suite-disagree.log 2>&1 &
SUITE=$!
(
  [ -f $O/cost2-habit.checks ] && mv $O/cost2-habit.checks $O/cost2-habit.checks-install15
  bash dev/fitcorpus/rscript.sh dev/startchk-cost2.R habit.Rmd > $O/cost2-16-habit.log 2>&1
  echo "VIGNETTE $(grep -h '^VIGNETTE' $O/cost2-16-habit.log) $(grep -c '' $O/cost2-habit.checks) checks $(date +%T)"
  J=$O/join-m8
  rm -rf $J; mkdir -p $J/logs
  ids=$(cut -f1 $O/join-base/results.tsv | tail -n +2 | sort -u)
  def=$(echo "$ids" | grep '^d-')
  rest=$(echo "$ids" | grep -v '^d-')
  echo "$def" | FC_MAX_DRAWS=5 xargs -P 1 -I{} bash -c \
    'bash dev/fitcorpus/rscript.sh dev/startchk-corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$NEW" $J
  echo "$rest" | FC_MAX_DRAWS=1 xargs -P 1 -I{} bash -c \
    'bash dev/fitcorpus/rscript.sh dev/startchk-corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$NEW" $J
  bash dev/fitcorpus/rscript.sh dev/startchk-corpus/bind.R $J > $J/logs/bind.log 2>&1
  echo "JOIN $(cat $J/logs/bind.log | tail -n 1) $(date +%T)"
) &
JOINP=$!
wait $SUITE
echo "SUITE $(tail -n 2 $O/suite-disagree.log | head -1) rows $(($(grep -c '' $O/suite-disagree.tsv) - 1)) $(date +%T)"
wait $JOINP
rm -f Rplots.pdf
bash dev/startchk-check.sh frmtmb > $O/check9.log 2>&1
echo "CHECK $(grep -h '^Status' dev/startchk-check/frmtmb/check.log | tr '\n' ' ') $(grep -h 'FAIL [0-9]* | WARN' dev/startchk-check/frmtmb/frmtmb.Rcheck/tests/testthat.Rout* | tail -n 1) $(date +%T)"
tgz=$(ls -t dev/startchk-check/frmtmb/frmtmb_*.tar.gz | head -1)
echo "COSTMED $(tar -xzOf $tgz frmtmb/man/frmtmb_control.Rd | grep -c COSTMED) in $tgz $(ls -l --time-style=+%T $tgz | awk '{print $6}')"
J=$O/join-m8
bash dev/fitcorpus/rscript.sh dev/startchk-score.R $J $O/join-base $O/timing2 > $O/score-m8.log 2>&1
bash dev/fitcorpus/rscript.sh dev/startchk-cap.R $J > $O/cap-m8.log 2>&1
bash dev/fitcorpus/rscript.sh dev/startchk-score3.R $J $O/join-m7 > $O/score3-m8-m7.log 2>&1
bash dev/startchk-mdiff.sh $O/join-m7 $J > $O/m7m8.log 2>&1
echo "SCORE $(grep -h '^this build' $O/score-m8.log | head -1) | m7m8 $(tail -n 1 $O/m7m8.log) $(date +%T)"
echo "STARTCHK DRIVE11 DONE $(date +%T)"
