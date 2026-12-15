#!/usr/bin/env bash
# Lane startchk: the user's starts_disagree text, N1 and N2 on install17.
#   1. install17, alone.
#   2. test-cert-starts and test-bcm-mpt, then the files where the suite
#      tracer saw starts_disagree (ald-fixed, fit-restart, gp-start).
#   3. N1: the boundary test under install15's rule and under this one.
# Run from the worktree root:  bash dev/startchk-drive13.sh
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
O=dev/startchk-out
P=$O/p17
LANE=C:/Users/adf44/source/r/wt-startchk-lib
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
mkdir -p $P
echo "START $(date +%T)"
bash dev/startchk-install.sh > $O/install17.log 2>&1
echo "INSTALL $(tail -n 1 $O/install17.log) $(date +%T)"
t() { NOT_CRAN=true FRMTMB_RELLIB=$LANE bash dev/fitcorpus/rscript.sh dev/startchk-run-tests.R frmtmb tests/testthat/test-$1.R > $P/test-$1.log 2>&1; }
export -f t
export P LANE
printf '%s\n' cert-starts bcm-mpt ald-fixed fit-restart gp-start | xargs -P 2 -I{} bash -c 't {}'
echo "TESTS $(grep -h '^RESULT' $P/test-*.log | tr '\n' ' ') $(date +%T)"
bash dev/fitcorpus/rscript.sh dev/startchk-n1.R > $O/n1.log 2>&1
echo "N1 $(grep -h 'rule' $O/n1.log | tr '\n' ' ') $(date +%T)"
echo "STARTCHK DRIVE13 DONE $(date +%T)"
