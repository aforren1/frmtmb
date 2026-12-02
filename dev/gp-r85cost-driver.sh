#!/usr/bin/env bash
# Lane gp, on frmtmb 0.85.0: the 7 core test files the plain per-file
# suite missed (its job list predated them), then the profile start's cost
# ratios again, lane against the start mocked off, interleaved in one
# process per job. At most two R processes. Progress and a final line in
# dev/gp-out/r85cost-driver.txt.
#   nohup bash dev/gp-r85cost-driver.sh > /dev/null 2>&1 &
WT=C:/Users/adf44/source/r/frmtmb-wt-gp
cd $WT
O=dev/gp-out
L=$O/r85cost-driver.txt
say() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" >> $L; }
: > $L
say "START pid $$"
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-gp-lib NOT_CRAN=true
bash dev/release/run-par.sh gp-missed dev/gp-missed.jobs 2 >/dev/null 2>&1
{ grep -h -a -m1 "^lib:" dev/release/gp-missed-files/*.txt | sort | uniq -c; cat dev/release/gp-missed.log; } > $O/r85-missed.txt
say "missed files: $(tail -1 dev/release/gp-missed.log)"
unset FRMTMB_RELLIB NOT_CRAN
( R_PARALLEL_PORT=11981 bash dev/gp-r.sh dev/gp-gscost.R $O/r85-gscost-1to5.txt 1:5
  R_PARALLEL_PORT=11981 bash dev/gp-r.sh dev/reviews/gp-rv-scope.R $O/r85-scope-sz.txt sz 1:4 ) &
( R_PARALLEL_PORT=11982 bash dev/gp-r.sh dev/gp-gscost.R $O/r85-gscost-6to10.txt 6:10
  R_PARALLEL_PORT=11982 bash dev/gp-r.sh dev/reviews/gp-rv-scope.R $O/r85-scope-gamma.txt gamma 1:4 ) &
wait
cat $O/r85-gscost-1to5.txt $O/r85-gscost-6to10.txt > $O/r85-gscost-all.txt
say "gscost: $(bash dev/gp-gscostsum.sh $O/r85-gscost-all.txt | grep '^SUM ')"
say "scope: $(bash dev/reviews/gp-rv-scopesum.sh $O/r85-scope-sz.txt $O/r85-scope-gamma.txt | tr '\n' ' ')"
say "GP R85COST DRIVER DONE"
