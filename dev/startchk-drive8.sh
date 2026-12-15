#!/usr/bin/env bash
# Lane startchk: the cost docs (keep 16 starts, main's decision). One R
# process at a time: install14, test-cert-starts.R, R CMD check alone.
# Run from the worktree root:  bash dev/startchk-drive8.sh
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
O=dev/startchk-out
LANE=C:/Users/adf44/source/r/wt-startchk-lib
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
echo "START $(date +%T)"
bash dev/startchk-install.sh > $O/install14.log 2>&1
echo "INSTALL $(tail -n 1 $O/install14.log) $(date +%T)"
NOT_CRAN=true FRMTMB_RELLIB=$LANE bash dev/fitcorpus/rscript.sh dev/startchk-run-tests.R frmtmb tests/testthat/test-cert-starts.R > $O/p13/r4-test-cert-starts.log 2>&1
echo "TEST $(grep -h '^RESULT' $O/p13/r4-test-cert-starts.log) $(grep -h 'RTMB' $O/p13/r4-test-cert-starts.log | head -1) $(date +%T)"
# a plot device of a probe or test left in the root stops the build
rm -f Rplots.pdf
bash dev/startchk-check.sh frmtmb > $O/check6.log 2>&1
echo "CHECK $(grep -h '^Status' dev/startchk-check/frmtmb/check.log | tr '\n' ' ') $(tail -n 1 $O/check6.log) $(date +%T)"
tgz=$(ls -t dev/startchk-check/frmtmb/frmtmb_*.tar.gz | head -1)
echo "COSTMED $(tar -xzOf $tgz frmtmb/man/frmtmb_control.Rd | grep -c COSTMED) COSTDOC $(tar -xzOf $tgz frmtmb/man/frmtmb_control.Rd | grep -c 'several times as long') in $tgz $(ls -l --time-style=+%T $tgz | awk '{print $6}')"
echo "STARTCHK DRIVE8 DONE $(date +%T)"
