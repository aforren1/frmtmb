#!/usr/bin/env bash
# The 0.89.0 consolidation's first whole scan of the merged build
# (rellib-r30): every test file of core and the eight extensions, one per
# process, NOT_CRAN only, three at a time, the job list built from the
# directories now. It measures how far the flat test's verdict reaches
# into the suites before main decides on it; it is not the release tier.
#   bash dev/rel089-scan1.sh     (final line "SCAN1 END <time>")
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true
L=dev/rel089-log
{
  for f in tests/testthat/test-*.R; do echo "frmtmb $ROOT/$f"; done
  for d in extensions/*/; do
    p=$(basename "$d")
    for f in "$d"tests/testthat/test-*.R; do echo "$p $ROOT/$f"; done
  done
} > $L/scan1.jobs
echo "dirs: core $(ls tests/testthat/test-*.R | wc -l), extensions $(ls extensions/*/tests/testthat/test-*.R | wc -l), jobs $(wc -l < $L/scan1.jobs)"
bash dev/release/run-par.sh rel089-scan1 $L/scan1.jobs 3
grep -v 'fail=0 err=0' dev/release/rel089-scan1.log > $L/scan1-bad.txt || true
echo "files not clean: $(grep -c '^RESULT\|^NO RESULT' $L/scan1-bad.txt)"
echo "SCAN1 END $(date '+%F %T')"
