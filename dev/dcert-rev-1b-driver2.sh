#!/bin/bash
# Reviewer driver 2: raw-coordinate probes, two R processes at a time.
cd /c/Users/adf44/source/r/frmtmb-wt-dcert || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
run() { R_PARALLEL_PORT=$2 "$R" dev/dcert-rev-1b-coord.R "$1" > "dev/dcert-rev-1b-coord-$1.log" 2>&1; }
( run d-gp-hsgp-sigz 11911; run d-gp-by-step 11912; run d-gp-zby-step 11913 ) &
( run d-gp-hbypois 11914; run d-nl-loose-pole 11915; run d-gp-byiso-step 11916 ) &
wait
echo "driver2 done"
