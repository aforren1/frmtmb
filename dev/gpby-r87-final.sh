#!/usr/bin/env bash
# Lane gpby (round of 2026-12-03): the final runs, one after another, at
# most two R processes at once, then one final line.
#   nohup bash dev/gpby-r87-final.sh > dev/gpby-r87-out/final-driver.log 2>&1 &
# 1. every suite (core and the eight extensions), one file per process,
#    NOT_CRAN=true, the job list built from the test directories now
# 2. core's gp() files with the brms fit tier on (FRMTMB_BRMS_FIT_TESTS)
# 3. the gp() start's test files under OpenBLAS 0.3.26 and 0.3.32 with
#    LAPACK (dev/ciharden-openblas.sh), then dev/ciharden-out/ removed
# 4. one-session runs, three orders, of core and frmtmb.sample
# 5. R CMD check --as-cran of core
cd /c/Users/adf44/source/r/frmtmb-wt-gpby || exit 1
OUT=dev/gpby-r87-out
export NOT_CRAN=true GPBY_ARM=after
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-gpby/dev/stan-cache
echo "START $(date +%H:%M:%S)"

jobs1=$OUT/suite.jobs
: > $jobs1
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> $jobs1; done
for e in extensions/*/; do
  p=$(basename "$e")
  for f in "$e"tests/testthat/test-*.R; do echo "$p $f" >> $jobs1; done
done
echo "suite jobs: $(wc -l < $jobs1)"
bash dev/gpby-r87-par.sh suite $jobs1 2
echo "STEP1 DONE $(date +%H:%M:%S)"

jobs2=$OUT/gated.jobs
: > $jobs2
for f in tests/testthat/test-*gp*.R; do echo "frmtmb $f" >> $jobs2; done
FRMTMB_BRMS_FIT_TESTS=true bash dev/gpby-r87-par.sh gated $jobs2 2
echo "STEP2 DONE $(date +%H:%M:%S)"

for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $OUT/openblas-$v-build.log 2>&1
  RS="dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
  if [ ! -x "$RS" ]; then echo "OPENBLAS $v: no Rscript"; continue; fi
  for f in test-gp-by.R test-gp-start.R test-gp-profile.R test-gp-ar-start.R; do
    "$RS" dev/gpby-r87-runtest.R frmtmb tests/testthat/$f \
      > $OUT/openblas-$v--$f.txt 2>&1
    echo "OPENBLAS $v $(grep -a '^RESULT' $OUT/openblas-$v--$f.txt | tail -1)"
  done
done
rm -rf dev/ciharden-out
echo "STEP3 DONE $(date +%H:%M:%S)"

bash dev/gpby-r87-sessions.sh sessions 2 frmtmb frmtmb.sample
echo "STEP4 DONE $(date +%H:%M:%S)"

bash dev/gpby-r87-check.sh
echo "FINAL DRIVER DONE $(date +%H:%M:%S)"
