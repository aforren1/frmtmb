#!/usr/bin/env bash
# reviewer of lane cert: separation beside a short stop, both builds
cd /c/Users/adf44/source/r/frmtmb-wt-cert
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
( "$RS" dev/cert-rev-sepshort.R lane > dev/cert-out/rev-sepshort-lane.log 2>&1 ) &
( "$RS" dev/cert-rev-sepshort.R base > dev/cert-out/rev-sepshort-base.log 2>&1 ) &
wait
