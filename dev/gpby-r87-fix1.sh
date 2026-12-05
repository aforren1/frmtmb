#!/usr/bin/env bash
# Lane gpby, fix round 1: the rerun, one step after another, at most two R
# processes at once, then one final line.
#   nohup bash dev/gpby-r87-fix1.sh > dev/gpby-r87-out/fix1-driver.log 2>&1 &
# 0. roxygenise and install core (gp_joint_steps = 3)
# 1. L3: the final test-gp-by.R on rellib-r25 (brms 2.24.0), gated, and
#    on the lane build, gated
# 2. test-gp-by.R, test-gp-start.R, test-gp-profile.R, test-gp-ar-start.R
#    on the lane build; the new test's assertion on 21 ulp variants
# 3. the core and frmtmb.sample suites, one file per process
# 4. R CMD check --as-cran of core
cd /c/Users/adf44/source/r/frmtmb-wt-gpby || exit 1
OUT=dev/gpby-r87-out
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-gpby/dev/stan-cache
echo "START $(date +%H:%M:%S)"
bash dev/gpby-r87-install.sh > $OUT/fix1-install.log 2>&1
echo "INSTALL $(tail -1 $OUT/fix1-install.log)"
grep -q "gp_joint_steps <- 3L" R/gp-start.R && echo "gp_joint_steps 3 in the tree"

T=tests/testthat/test-gp-by.R
( GPBY_ARM=before FRMTMB_BRMS_FIT_TESTS=true bash dev/gpby-r87-run.sh \
    $OUT/fix1-l3-before.log dev/gpby-r87-runtest.R frmtmb $T ) &
( GPBY_ARM=after FRMTMB_BRMS_FIT_TESTS=true bash dev/gpby-r87-run.sh \
    $OUT/fix1-l3-after.log dev/gpby-r87-runtest.R frmtmb $T ) &
wait
for a in before after; do
  echo "L3 $a $(grep -a '^lib:' $OUT/fix1-l3-$a.log | head -1)"
  echo "L3 $a $(grep -a '^RESULT' $OUT/fix1-l3-$a.log)"
  grep -a "^DETAIL" $OUT/fix1-l3-$a.log | cut -c1-200
done
echo "STEP1 DONE $(date +%H:%M:%S)"

jobs=$OUT/fix1-gp.jobs
: > $jobs
for f in test-gp-by.R test-gp-start.R test-gp-profile.R test-gp-ar-start.R; do
  echo "frmtmb tests/testthat/$f" >> $jobs
done
GPBY_ARM=after bash dev/gpby-r87-par.sh fix1gp $jobs 2
grep -a "^RESULT\|ran" $OUT/fix1gp.log
bash dev/gpby-r87-run.sh $OUT/fix1-ulp-after.log dev/gpby-r87-ulp.R after
grep -a "ULPSUM\|^ARM" $OUT/fix1-ulp-after.log
echo "STEP2 DONE $(date +%H:%M:%S)"

jobs3=$OUT/fix1-suite.jobs
: > $jobs3
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> $jobs3; done
for f in extensions/frmtmb.sample/tests/testthat/test-*.R; do
  echo "frmtmb.sample $f" >> $jobs3
done
echo "suite jobs: $(wc -l < $jobs3)"
GPBY_ARM=after bash dev/gpby-r87-par.sh fix1suite $jobs3 2
echo "STEP3 DONE $(date +%H:%M:%S)"

bash dev/gpby-r87-check.sh
echo "FIX1 DRIVER DONE $(date +%H:%M:%S)"
