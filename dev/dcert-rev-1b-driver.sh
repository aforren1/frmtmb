#!/bin/bash
# Reviewer driver: runs dev/dcert-rev-1b-locmax.R for 6 silent cases, two R
# processes at a time, one case per process. Logs dev/dcert-rev-1b-<id>.log.
cd /c/Users/adf44/source/r/frmtmb-wt-dcert || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
run() { R_PARALLEL_PORT=$2 "$R" dev/dcert-rev-1b-locmax.R "$1" 0 > "dev/dcert-rev-1b-$1.log" 2>&1; }
( run d-gp-by-step 11901; run d-nl-loose-pole 11902; run d-alias-ri-reml 11903 ) &
( run d-gp-hsgp-sigz 11904; run d-gp-hbypois 11905; run d-nl-cumpow-s22 11906 ) &
wait
echo "driver done"
