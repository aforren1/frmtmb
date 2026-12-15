#!/usr/bin/env bash
# Lane startchk: the review's punch list (M1 a refit kept only at a
# regular maximum, M2 "unreached" only on an anchored rule, m2 an
# unreadable fit value, m3 a block of tier U). Two R processes at most.
#   1. install15, alone.
#   2. test-cert-starts beside test-cert; the unpinned and touched files,
#      test-fit-restart and test-conditions-census, two at a time.
#   3. test-cert-starts under OpenBLAS 0.3.26 and 0.3.32.
#   4. R CMD check alone; COSTMED.
#   5. join-m7; the timing on this build (timing2); the scores against
#      rellib-r31, join-m5 and join-m6.
# Run from the worktree root:  bash dev/startchk-drive9.sh
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
O=dev/startchk-out
P=$O/p15
LANE=C:/Users/adf44/source/r/wt-startchk-lib
NEW="$LANE;C:/Users/adf44/source/r/rellib-r31"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
mkdir -p $P
echo "START $(date +%T)"
bash dev/startchk-install.sh > $O/install15.log 2>&1
echo "INSTALL $(tail -n 1 $O/install15.log) $(date +%T)"
t() { NOT_CRAN=true FRMTMB_RELLIB=$LANE bash dev/fitcorpus/rscript.sh dev/startchk-run-tests.R frmtmb tests/testthat/test-$1.R > $P/test-$1.log 2>&1; }
export -f t
export P LANE
t cert-starts & t cert & wait
echo "TEST $(grep -h '^RESULT' $P/test-cert-starts.log $P/test-cert.log | tr '\n' ' ') $(date +%T)"
printf '%s\n' gp-start se-conv brms-layout gp-ar-start bcm-mpt fit-restart conditions-census | xargs -P 2 -I{} bash -c 't {}'
echo "TESTS $(grep -h '^RESULT' $P/test-gp-start.log $P/test-se-conv.log $P/test-brms-layout.log $P/test-gp-ar-start.log $P/test-bcm-mpt.log $P/test-fit-restart.log $P/test-conditions-census.log | tr '\n' ' ') $(date +%T)"
for v in 0.3.26 0.3.32; do
  X=dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe
  [ -x "$X" ] || bash dev/ciharden-openblas.sh $v lapack > $O/openblas5-$v-build.log 2>&1
  NOT_CRAN=true FRMTMB_RELLIB=$LANE "$X" dev/startchk-run-tests.R frmtmb \
    tests/testthat/test-cert-starts.R > $P/openblas-$v-cert-starts.log 2>&1
  echo "OPENBLAS $v $(grep -h '^RESULT' $P/openblas-$v-cert-starts.log) $(grep -h 'RTMB' $P/openblas-$v-cert-starts.log | head -1) $(date +%T)"
done
rm -f Rplots.pdf
bash dev/startchk-check.sh frmtmb > $O/check7.log 2>&1
echo "CHECK $(grep -h '^Status' dev/startchk-check/frmtmb/check.log | tr '\n' ' ') $(tail -n 1 $O/check7.log) $(date +%T)"
tgz=$(ls -t dev/startchk-check/frmtmb/frmtmb_*.tar.gz | head -1)
echo "COSTMED $(tar -xzOf $tgz frmtmb/man/frmtmb_control.Rd | grep -c COSTMED) in $tgz $(ls -l --time-style=+%T $tgz | awk '{print $6}')"
J=$O/join-m7
rm -rf $J; mkdir -p $J/logs
ids=$(cut -f1 $O/join-base/results.tsv | tail -n +2 | sort -u)
def=$(echo "$ids" | grep '^d-')
rest=$(echo "$ids" | grep -v '^d-')
echo "$def" | FC_MAX_DRAWS=5 xargs -P 2 -I{} bash -c \
  'bash dev/fitcorpus/rscript.sh dev/startchk-corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$NEW" $J
echo "$rest" | FC_MAX_DRAWS=1 xargs -P 2 -I{} bash -c \
  'bash dev/fitcorpus/rscript.sh dev/startchk-corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$NEW" $J
bash dev/fitcorpus/rscript.sh dev/startchk-corpus/bind.R $J > $J/logs/bind.log 2>&1
echo "JOIN $(cat $J/logs/bind.log) $(date +%T)"
T2=$O/timing2
rm -rf $T2; mkdir -p $T2/logs
cat $O/timing-ids.txt | xargs -P 2 -I{} bash -c \
  'bash dev/fitcorpus/rscript.sh dev/startchk-timing.R "$0" "$1" {} > "$1/logs/{}.log" 2>&1' "$NEW" $T2
echo "TIMING $(ls $T2/*.tsv 2>/dev/null | wc -l) of $(wc -l < $O/timing-ids.txt) $(date +%T)"
bash dev/fitcorpus/rscript.sh dev/startchk-score.R $J $O/join-base $T2 > $O/score-m7.log 2>&1
bash dev/fitcorpus/rscript.sh dev/startchk-cap.R $J > $O/cap-m7.log 2>&1
bash dev/fitcorpus/rscript.sh dev/startchk-score3.R $J $O/join-m5 > $O/score3-m7-m5.log 2>&1
bash dev/fitcorpus/rscript.sh dev/startchk-score3.R $J $O/join-m6 > $O/score3-m7-m6.log 2>&1
bash dev/startchk-mdiff.sh $O/join-m5 $J > $O/m5m7.log 2>&1
bash dev/startchk-mdiff.sh $O/join-m6 $J > $O/m6m7.log 2>&1
echo "SCORE $(grep -h '^this build' $O/score-m7.log | head -1) | m5m7 $(tail -n 1 $O/m5m7.log) | m6m7 $(tail -n 1 $O/m6m7.log) $(date +%T)"
echo "STARTCHK DRIVE9 DONE $(date +%T)"
