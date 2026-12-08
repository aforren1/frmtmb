#!/usr/bin/env bash
# Reviewer of lane aldglobal2: frm_bootstrap() cost, base and lane
# alternated in one window (one R process at a time).
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/reviews/aldglobal2-rv-out
for rep in 1 2; do
  for arm in base lane; do
    "$R" dev/reviews/aldglobal2-rv-boot.R $arm 200 20 1 > $O/boot-$arm-200-r$rep.txt 2>&1
  done
done
for arm in base lane; do
  "$R" dev/reviews/aldglobal2-rv-boot.R $arm 1000 5 1 > $O/boot-$arm-1000.txt 2>&1
done
echo "DRV3 DONE"
