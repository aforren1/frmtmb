#!/usr/bin/env bash
# Reviewer of lane aldglobal2: the short probes, one R process at a time.
cd /c/Users/adf44/source/r/frmtmb-wt-aldglobal2
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/reviews/aldglobal2-rv-out
"$R" dev/reviews/aldglobal2-rv-lnorm.R base lnorm 1 > $O/dflt-base-lnorm-1.txt 2>&1
"$R" dev/reviews/aldglobal2-rv-lnorm.R base chisq 1 > $O/dflt-base-chisq-1.txt 2>&1
"$R" dev/reviews/aldglobal2-rv-refuse.R base > $O/refuse-base.txt 2>&1
"$R" dev/reviews/aldglobal2-rv-refuse.R lane > $O/refuse-lane.txt 2>&1
"$R" dev/reviews/aldglobal2-rv-same.R base > $O/same-base.txt 2>&1
"$R" dev/reviews/aldglobal2-rv-same.R lane > $O/same-lane.txt 2>&1
"$R" dev/reviews/aldglobal2-rv-route.R lane > $O/route-lane.txt 2>&1
"$R" dev/reviews/aldglobal2-rv-nestmem.R lane "c(2000, 20000, 100000)" > $O/nestmem-lane.txt 2>&1
"$R" dev/reviews/aldglobal2-rv-knobs.R > $O/knobs-lane.txt 2>&1
echo "DRV2 DONE"
