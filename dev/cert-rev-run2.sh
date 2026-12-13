#!/usr/bin/env bash
# reviewer of lane cert: two probe parts at once, each its own Rscript
cd /c/Users/adf44/source/r/frmtmb-wt-cert
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
( "$RS" dev/cert-rev-probe.R lane quad > dev/cert-out/rev-quad-lane.log 2>&1 ) &
( "$RS" dev/cert-rev-probe.R lane tier > dev/cert-out/rev-tier-lane.log 2>&1 ) &
wait
