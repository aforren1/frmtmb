#!/bin/bash
# Review of lane smoothsd: run every design of smoothsd-review-designs.R
# in one arm. Usage: bash <this> before|after seeds
cd /c/Users/adf44/source/r/frmtmb-wt-smoothsd || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true SMOOTHSD_ARM=$1
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
for d in concur musig musig2 smre byfac f11b t2lin; do
  "$R" dev/reviews/smoothsd-review-designs.R $d "$2" \
    > dev/reviews/smoothsd-review-designs-$1-$d.log 2>&1
done
echo DONE > dev/reviews/smoothsd-review-designs-$1.done
