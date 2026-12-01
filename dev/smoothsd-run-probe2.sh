#!/bin/bash
# Lane smoothsd: run dev/smoothsd-probe2.R over a list of designs, one R
# process at a time, into dev/smoothsd-out/probe2-<id>.txt.
# Usage: bash dev/smoothsd-run-probe2.sh "<ids>" <seeds>
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
cd /c/Users/adf44/source/r/frmtmb-wt-smoothsd
for id in $1; do
  SMOOTHSD_ARM=${SMOOTHSD_ARM:-before} "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" \
    dev/smoothsd-probe2.R $id "$2" 2>&1 | grep -v "Gu & W" \
    > dev/smoothsd-out/probe2-$id.txt
done
