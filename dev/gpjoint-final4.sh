#!/usr/bin/env bash
# Lane gpjoint (round of 2026-12-05): the final runs, at most two R
# processes at once, then one final line.
#   nohup bash dev/gpjoint-final4.sh > dev/gpjoint-out/final4-driver.log 2>&1 &
# 1. every suite (core and the eight extensions), one file per process,
#    NOT_CRAN=true, the job list built from the test directories now
#    (dev/release/run-par.sh, tier gpjsuite)
# 2. core's gp() files with the brms fit tier on (tier gpjgated)
# 3. the gp() start's test files under OpenBLAS 0.3.26 and 0.3.32 with
#    LAPACK (dev/ciharden-openblas.sh), then dev/ciharden-out/ removed
# 4. one-session runs, three orders, of all nine suites (tier gpjsess)
# 5. R CMD check --as-cran of core
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
OUT=dev/gpjoint-out
export NOT_CRAN=true
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-gpjoint-lib;C:/Users/adf44/source/r/rellib-r27"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-gpjoint/dev/stan-cache
echo "START $(date +%H:%M:%S)"

jobs1=$OUT/suite.jobs
: > $jobs1
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> $jobs1; done
for e in extensions/*/; do
  p=$(basename "$e")
  for f in "$e"tests/testthat/test-*.R; do echo "$p $f" >> $jobs1; done
done
echo "suite jobs: $(wc -l < $jobs1)"
bash dev/release/run-par.sh gpjsuite $jobs1 2
echo "STEP1 DONE $(date +%H:%M:%S)"

jobs2=$OUT/gated.jobs
: > $jobs2
for f in tests/testthat/test-*gp*.R; do echo "frmtmb $f" >> $jobs2; done
FRMTMB_BRMS_FIT_TESTS=true bash dev/release/run-par.sh gpjgated $jobs2 2
echo "STEP2 DONE $(date +%H:%M:%S)"

for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $OUT/openblas-$v-build.log 2>&1
  RS="dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
  if [ ! -x "$RS" ]; then echo "OPENBLAS $v: no Rscript"; continue; fi
  for f in test-gp-by.R test-gp-start.R test-gp-profile.R test-gp-ar-start.R; do
    "$RS" dev/gpjoint-test.R lane frmtmb tests/testthat/$f \
      > $OUT/openblas-$v--$f.txt 2>&1
    echo "OPENBLAS $v $(grep -a '^RESULT' $OUT/openblas-$v--$f.txt | tail -1)"
  done
  "$RS" dev/gpjoint-ulp.R lane 0:20 > $OUT/openblas-$v--ulp.txt 2>&1
  grep -a "^ULPSUM" $OUT/openblas-$v--ulp.txt | sed "s/^/OPENBLAS $v /"
done
rm -rf dev/ciharden-out
echo "STEP3 DONE $(date +%H:%M:%S)"

bash dev/release/run-sessions.sh gpjsess 2
echo "STEP4 DONE $(date +%H:%M:%S)"

bash dev/gpjoint-check.sh
echo "FINAL4 DRIVER DONE $(date +%H:%M:%S)"
