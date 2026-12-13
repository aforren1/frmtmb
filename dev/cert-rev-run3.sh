#!/usr/bin/env bash
# reviewer of lane cert: quadrature search and cost probe, one Rscript each
cd /c/Users/adf44/source/r/frmtmb-wt-cert
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
( "$RS" dev/cert-rev-quad.R > dev/cert-out/rev-quadsearch-lane.log 2>&1 ) &
( "$RS" dev/cert-rev-probe.R lane cost > dev/cert-out/rev-cost-lane.log 2>&1 ) &
wait
