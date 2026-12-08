#!/usr/bin/env bash
# After run-cost2.sh (msys PID $1): the two gpdraw readings main asked for,
# one process at a time: the draw at 2000 positions with the 500-position
# design (y ~ gp(x) + (1 | g), ML and REML, 5 draws; stopped after 30 min),
# and dev/gpdraw-time.R (the field draw's cost against the mode), both arms.
# Final line "POST END".
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel088 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
C=dev/rel088-kt/cost2
while kill -0 "$1" 2>/dev/null; do sleep 20; done
t0=$(date +%s); timeout 1800 "$RS" $C/gpdraw-gpdraw-rv-time.R lane 2000 5 > $C/out/gpdraw-time-2000-lane.txt 2>&1
echo "ITEM gpdraw-time-2000-lane exit $? $(date +%FT%T) $(( $(date +%s) - t0 ))s" >> $C/out/queue.txt
t0=$(date +%s); "$RS" $C/gpdraw-gpdraw-time.R base > $C/out/gpdraw-time-base.txt 2>&1
echo "ITEM gpdraw-time-base exit $? $(date +%FT%T) $(( $(date +%s) - t0 ))s" >> $C/out/queue.txt
t0=$(date +%s); "$RS" $C/gpdraw-gpdraw-time.R lane > $C/out/gpdraw-time-lane.txt 2>&1
echo "ITEM gpdraw-time-lane exit $? $(date +%FT%T) $(( $(date +%s) - t0 ))s" >> $C/out/queue.txt
echo "POST END $(date '+%F %T')" >> $C/out/queue.txt
