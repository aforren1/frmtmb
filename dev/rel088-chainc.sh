#!/usr/bin/env bash
# After dev/rel088-chain.sh (msys PID $1) ends: bin 2 of the ported suite
# (dev/brmsport-bin2-all.sh; its log folder was missing when the chain's
# port phase ran), with the generated test files hashed before and after
# so a regenerated file the tiers did not run is seen; then whether
# frmtmb.sample 0.32.0 needs the new core (its suite, plain, on a library
# holding only the new frmtmb.sample, ahead of rellib-r27). Two R
# processes at most. Final line "CHAINC END".
#   bash dev/rel088-chainc.sh <chain pid>
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel088 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export GIT_OPTIONAL_LOCKS=0
L=dev/rel088-log
while kill -0 "$1" 2>/dev/null; do sleep 30; done
echo "chain ended $(date '+%F %T')"
hash_tests() { git hash-object tests/testthat/test-*.R extensions/*/tests/testthat/test-*.R | paste - <(ls tests/testthat/test-*.R extensions/*/tests/testthat/test-*.R); }
hash_tests > $L/tests-hash-before-bin2.txt
mkdir -p dev/brmsport-bin2-log
FRMTMB_PORT_LIB=C:/Users/adf44/source/r/rellib-r28 sh dev/brmsport-bin2-all.sh > $L/bin2-all.txt 2>&1
echo "bin2-all exit $?"; tail -10 $L/bin2-all.txt
hash_tests > $L/tests-hash-after-bin2.txt
echo "test files the bin-2 gen changed: $(diff $L/tests-hash-before-bin2.txt $L/tests-hash-after-bin2.txt | grep -c '^>')"
diff $L/tests-hash-before-bin2.txt $L/tests-hash-after-bin2.txt | grep '^>'
SL=$L/samplelib
rm -rf $SL; mkdir -p $SL
cp -r C:/Users/adf44/source/r/rellib-r28/frmtmb.sample $SL/
ls extensions/frmtmb.sample/tests/testthat/test-*.R | sed "s|^|frmtmb.sample $PWD/|" > $L/sample.jobs
echo "sample files: $(wc -l < $L/sample.jobs)"
CIHARDEN_UNGATED=true ROUND_BASE=C:/Users/adf44/source/r/rellib-r27 \
  bash dev/ciharden-scan.sh r088-sample-on-r27 ref "$(cd $SL && pwd -W)" 2 $L/sample.jobs > $L/sample-on-r27.txt 2>&1
tail -1 dev/ciharden-log/r088-sample-on-r27.sum
grep -h '^lib:' dev/ciharden-log/r088-sample-on-r27-suite/*.txt | awk '{print $2, $3, $4, $6, $7}' | sort | uniq -c
grep -L 'fail=0 err=0' dev/ciharden-log/r088-sample-on-r27-suite/*.txt
echo "CHAINC END $(date '+%F %T')"
