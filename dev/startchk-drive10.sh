#!/usr/bin/env bash
# Lane startchk: the cost on the final build (install15), then R CMD
# check alone on the final test files. Two R processes at most.
#   1. vignettes and examples with the check on and off, side by side
#      (dev/startchk-cost.R; cost15-on.tsv, cost15-off.tsv).
#   2. cost2 on case-studies and habit, side by side (the install13
#      lines are kept as cost2-<vignette>.checks-install13).
#   3. R CMD check alone; COSTMED.
# Run from the worktree root:  bash dev/startchk-drive10.sh
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
O=dev/startchk-out
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
echo "START $(date +%T)"
bash dev/fitcorpus/rscript.sh dev/startchk-cost.R on $O/cost15-on.tsv > $O/cost15-on.log 2>&1 &
bash dev/fitcorpus/rscript.sh dev/startchk-cost.R off $O/cost15-off.tsv > $O/cost15-off.log 2>&1 &
wait
bash dev/startchk-cost-sum.sh $O/cost15-on.tsv $O/cost15-off.tsv > $O/cost15-sum.log 2>&1
echo "COST $(grep -h '^TOTAL' $O/cost15-sum.log | tr '\n' ' ') $(date +%T)"
for v in case-studies habit; do
  [ -f $O/cost2-$v.checks ] && mv $O/cost2-$v.checks $O/cost2-$v.checks-install13
done
bash dev/fitcorpus/rscript.sh dev/startchk-cost2.R case-studies.Rmd > $O/cost2-15-case-studies.log 2>&1 &
bash dev/fitcorpus/rscript.sh dev/startchk-cost2.R habit.Rmd > $O/cost2-15-habit.log 2>&1 &
wait
echo "COST2 $(tail -n 1 $O/cost2-15-case-studies.log) / $(tail -n 1 $O/cost2-15-habit.log) $(date +%T)"
rm -f Rplots.pdf
bash dev/startchk-check.sh frmtmb > $O/check8.log 2>&1
echo "CHECK $(grep -h '^Status' dev/startchk-check/frmtmb/check.log | tr '\n' ' ') $(tail -n 1 $O/check8.log) $(date +%T)"
tgz=$(ls -t dev/startchk-check/frmtmb/frmtmb_*.tar.gz | head -1)
echo "COSTMED $(tar -xzOf $tgz frmtmb/man/frmtmb_control.Rd | grep -c COSTMED) in $tgz $(ls -l --time-style=+%T $tgz | awk '{print $6}')"
echo "STARTCHK DRIVE10 DONE $(date +%T)"
