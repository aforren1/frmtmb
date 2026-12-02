#!/usr/bin/env bash
# Lane gp, fix round 3: the roxygen check of R/gp-by.R, a reinstall into
# wt-gp-lib (which roxygenises the tree), the Rd compared again after it,
# and every test-gp-*.R file one per process. At most two R processes.
# Progress and a final line in dev/gp-out/fix3-driver.txt.
#   nohup bash dev/gp-fix3-driver.sh > /dev/null 2>&1 &
WT=C:/Users/adf44/source/r/frmtmb-wt-gp
cd $WT
O=dev/gp-out
L=$O/fix3-driver.txt
say() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" >> $L; }
: > $L
say "START pid $$"
bash dev/gp-r.sh dev/gp-roxycheck.R $O/fix3-roxycheck.txt
say "roxycheck: $(grep '^ROXY' $O/fix3-roxycheck.txt) | $(grep '^RD' $O/fix3-roxycheck.txt)"
bash dev/gp-install.sh $WT $O/install14.txt
say "install: $(tail -1 $O/install14.txt); @aliases lines in the roxygenise log: $(grep -c '@aliases' $O/install14.txt)"
if cmp -s man/frmtmb-gp.Rd $O/frmtmb-gp-expected.Rd.txt; then
  say "Rd after roxygenise: identical to the hand-edited one"
else
  say "Rd after roxygenise: CHANGED"
fi
ls tests/testthat/test-gp-*.R | sed 's/^/frmtmb /' > dev/gp-fix3.jobs
FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-gp-lib NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true \
  bash dev/release/run-par.sh gp-fix3 dev/gp-fix3.jobs 2 >/dev/null 2>&1
{ grep -h -a -m1 "^lib:" dev/release/gp-fix3-files/*.txt | sort | uniq -c; cat dev/release/gp-fix3.log; } > $O/fix3-tests.txt
say "tests: $(tail -1 dev/release/gp-fix3.log); $(grep -c '^RESULT.*fail=0 err=0 skip=0 warn=0' dev/release/gp-fix3.log) files clean"
say "GP FIX3 DRIVER DONE"
