#!/usr/bin/env bash
# Reviewer short-check round 2: cauchit fit timings, interleaved
# base, lane, lane, base; one R at a time.
cd /c/Users/adf44/source/r/frmtmb-wt-ordinal
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/reviews/ordinal-rv-out
i=0
for a in base lane lane base; do
  i=$((i+1))
  RV_ARM=$a "$R" dev/reviews/ordinal-rv-cauchit.R > $O/fix2-cauchit-$a-$i.txt 2>&1
done
echo "FIX2 DRIVER DONE" > $O/fix2-driver.done
