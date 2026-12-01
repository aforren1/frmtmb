#!/bin/bash
# Lane smoothsd: dev/smoothsd-timed-tests.R over a list of core test
# files, one R process per file, one at a time, into
# dev/smoothsd-timed-<arm>-out/<file>.txt.
# Usage: SMOOTHSD_ARM=before|after [SMOOTHSD_TAG=-fx1] bash dev/smoothsd-timed.sh <list>
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
cd /c/Users/adf44/source/r/frmtmb-wt-smoothsd
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-smoothsd/dev/stan-cache
arm=${SMOOTHSD_ARM:-after}
out=dev/smoothsd-timed-$arm${SMOOTHSD_TAG:-}-out
mkdir -p $out
while read -r f; do
  "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/smoothsd-timed-tests.R \
    frmtmb "$f" > $out/$(basename "$f" .R).txt 2>&1
done < "$1"
echo done > $out/DONE
