#!/usr/bin/env bash
# Lane flat, punch list: after the session run, in order: reinstall the
# punch-list build into wt-flat-lib; test-cert-flat.R in its own process;
# the [CERT 6.4] rerun (dev/flat-accept2-driver.sh, two processes) and
# its join (dev/flat-join2.R); then, two at a time, the OpenBLAS test
# runs (dev/flat-openblas-test.sh, one process) beside R CMD check
# --as-cran of core (dev/flat-check.sh, one process), and after the
# OpenBLAS runs the base-build session run (dev/flat-session-base.sh).
# Final line
# "PUNCH DONE".
#   bash dev/flat-punch.sh > dev/flat-out/punch-driver.log 2>&1
cd /c/Users/adf44/source/r/frmtmb-wt-flat || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
echo "== install $(date +%T)"
bash dev/flat-install.sh 2>&1 | tail -2
echo "== test file $(date +%T)"
NOT_CRAN=true "$R" dev/flat-test1.R > dev/flat-out/test-ref2.log 2>&1
grep -E '^file|lib:' dev/flat-out/test-ref2.log
echo "== accept2 $(date +%T)"
bash dev/flat-accept2-driver.sh > dev/flat-out/accept2-driver.log 2>&1
tail -1 dev/flat-out/accept2-driver.log
grep -v 'rc=0' dev/flat-out/accept2-driver.log | grep -v DONE
"$R" dev/flat-join2.R > dev/flat-join2.log 2>&1
tail -1 dev/flat-join2.log
echo "== openblas and check $(date +%T)"
( bash dev/flat-openblas-test.sh > dev/flat-out/openblas-test-driver.log 2>&1
  bash dev/flat-session-base.sh > dev/flat-out/session-base-driver.log 2>&1 ) &
pa=$!
bash dev/flat-check.sh frmtmb > dev/flat-out/check2-driver.log 2>&1 &
pb=$!
wait $pa $pb
tail -3 dev/flat-out/openblas-test-driver.log
cat dev/flat-out/check2-driver.log
cat dev/flat-out/session-base-driver.log
echo "PUNCH DONE $(date +%T)"
