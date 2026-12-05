#!/usr/bin/env bash
# Reviewer driver: perf base then lane, then perf base and lane again
# (interleaved order against drift), one R at a time.
cd /c/Users/adf44/source/r/frmtmb-wt-ordinal
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/reviews/ordinal-rv-out
RV_ARM=base "$R" dev/reviews/ordinal-rv-perf.R > $O/perf-base-1.txt 2>&1
RV_ARM=lane "$R" dev/reviews/ordinal-rv-perf.R > $O/perf-lane-1.txt 2>&1
RV_ARM=lane "$R" dev/reviews/ordinal-rv-perf.R > $O/perf-lane-2.txt 2>&1
RV_ARM=base "$R" dev/reviews/ordinal-rv-perf.R > $O/perf-base-2.txt 2>&1
echo "PERF DRIVER DONE" > $O/perf-driver.done
