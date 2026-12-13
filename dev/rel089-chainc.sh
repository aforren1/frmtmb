#!/usr/bin/env bash
# After dev/rel089-chain.sh (msys PID $1) ends: bin 2 of the ported suite
# (dev/brmsport-bin2-all.sh; its log folder, gitignored, was missing when
# the chain's port phase ran, as at 0.88.0), with the generated test files
# hashed before and after so a regenerated file the tiers did not run is
# seen; then the ledger diff against 0.88.0's. Two R processes at most.
# Final line "CHAINC END". Adapted from dev/rel088-chainc.sh.
#   bash dev/rel089-chainc.sh <chain pid>
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/rel089-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export GIT_OPTIONAL_LOCKS=0
L=dev/rel089-log
while kill -0 "$1" 2>/dev/null; do sleep 30; done
echo "chain ended $(date '+%F %T')"
hash_tests() { git hash-object tests/testthat/test-*.R extensions/*/tests/testthat/test-*.R | paste - <(ls tests/testthat/test-*.R extensions/*/tests/testthat/test-*.R); }
hash_tests > $L/tests-hash-before-bin2.txt
mkdir -p dev/brmsport-bin2-log
FRMTMB_PORT_LIB=C:/Users/adf44/source/r/rellib-r30 FRMTMB_PORT_EXTENSIONS=all \
  sh dev/brmsport-bin2-all.sh > $L/bin2-all.txt 2>&1
echo "bin2-all exit $?"; tail -10 $L/bin2-all.txt
hash_tests > $L/tests-hash-after-bin2.txt
echo "test files the bin-2 gen changed: $(diff $L/tests-hash-before-bin2.txt $L/tests-hash-after-bin2.txt | grep -c '^>')"
diff $L/tests-hash-before-bin2.txt $L/tests-hash-after-bin2.txt | grep '^>'
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/rel089-ledger-diff.R > $L/ledger-diff.txt 2>&1
echo "ledger-diff exit $?"
echo "CHAINC END $(date '+%F %T')"
