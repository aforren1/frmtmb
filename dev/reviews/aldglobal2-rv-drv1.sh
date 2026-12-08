#!/usr/bin/env bash
# Reviewer of lane aldglobal2: default-cap fits on the classes that did
# not settle within 10,000 linear programs, one after another.
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/reviews/aldglobal2-rv-out
for c in "lnorm 1" "chisq 1" "zout 1"; do
  set -- $c
  "$R" dev/reviews/aldglobal2-rv-lnorm.R lane $1 $2 > $O/dflt-lane-$1-$2.txt 2>&1
done
echo "DRV1 DONE"
