#!/usr/bin/env bash
# Lane gpjoint, fix round 1 (review dev/reviews/2026-12-06-gpjoint.md):
# what the fixes reach, at most two R processes at once, then one line.
#   nohup bash dev/gpjoint-final6.sh > dev/gpjoint-out/final6-driver.log 2>&1 &
# A: the grid (off and lane arms in one process, 660 + 80 rows, first
#    half and controls), the review's M1 grid on the lane and its
#    comparison, the review's H1 rows, roundings (L1) and bootstrap cost
# B: the grid's second half, then the gp test files of core and the
#    extensions, one per process
# then: the plain tier (every suite, one file per process, 2 at once),
# OpenBLAS 0.3.26 and 0.3.32 with LAPACK on core's gp files, and R CMD
# check --as-cran of core
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
OUT=dev/gpjoint-out
export NOT_CRAN=true
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-gpjoint-lib;C:/Users/adf44/source/r/rellib-r27"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-gpjoint/dev/stan-cache
R() { bash dev/gpjoint-run.sh "$@"; }
echo "START $(date +%H:%M:%S)"
(
  R $OUT/fgrid-a.log dev/gpjoint-fgrid.R $OUT/rows-a.txt
  R $OUT/fgrid-ctrl.log dev/gpjoint-fgrid.R $OUT/rows-ctrl.txt
  R $OUT/rv/hs-lane.log dev/reviews/gpjoint-rv-hs.R lane hk5,hk40,hby,hani,hsigz,hpois,hbypois 1:2 "c(40, 80)" 1
  R $OUT/rv/hscmp.log dev/gpjoint-hscmp.R
  R $OUT/rv/confirm-lane.log dev/reviews/gpjoint-rv-confirm.R lane gx005:multi:60:12,gx01:multi:60:18,gbylow:multi:80:13
  R $OUT/rv/ulp.log dev/reviews/gpjoint-rv-ulp.R rv:bymix:wig:40:1,rv:bymix:wig:40:2,rv:bymix:wig:40:3,rv:bymix:wig:40:4,rv:zby:wig:40:4,rv:by3:wig:40:1 12
  R $OUT/rv/boot.log dev/reviews/gpjoint-rv-boot.R 10 2
  echo "CHAIN A DONE $(date +%H:%M:%S)"
) &
pa=$!
(
  R $OUT/fgrid-b.log dev/gpjoint-fgrid.R $OUT/rows-b.txt
  jg=$OUT/gp6.jobs
  : > $jg
  for f in tests/testthat/test-*gp*.R; do echo "frmtmb $f" >> $jg; done
  for e in extensions/*/; do
    p=$(basename "$e")
    for f in "$e"tests/testthat/test-*gp*.R; do
      [ -f "$f" ] && echo "$p $f" >> $jg
    done
  done
  bash dev/release/run-par.sh gpj6gp $jg 1
  echo "CHAIN B DONE $(date +%H:%M:%S)"
) &
pb=$!
wait $pa $pb
echo "STEP1 DONE $(date +%H:%M:%S)"

jobs1=$OUT/suite6.jobs
: > $jobs1
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> $jobs1; done
for e in extensions/*/; do
  p=$(basename "$e")
  for f in "$e"tests/testthat/test-*.R; do echo "$p $f" >> $jobs1; done
done
echo "suite jobs: $(wc -l < $jobs1)"
bash dev/release/run-par.sh gpj6suite $jobs1 2
echo "STEP2 DONE $(date +%H:%M:%S)"

for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $OUT/openblas6-$v-build.log 2>&1
  RS="dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
  if [ ! -x "$RS" ]; then echo "OPENBLAS $v: no Rscript"; continue; fi
  for f in test-gp-by.R test-gp-start.R test-gp-profile.R test-gp-ar-start.R; do
    "$RS" dev/gpjoint-test.R lane frmtmb tests/testthat/$f \
      > $OUT/openblas6-$v--$f.txt 2>&1
    echo "OPENBLAS $v $(grep -a '^RESULT' $OUT/openblas6-$v--$f.txt | tail -1)"
  done
  "$RS" dev/gpjoint-ulp.R lane 0:20 > $OUT/openblas6-$v--ulp.txt 2>&1
  grep -a "^ULPSUM" $OUT/openblas6-$v--ulp.txt | sed "s/^/OPENBLAS $v /"
done
rm -rf dev/ciharden-out
echo "STEP3 DONE $(date +%H:%M:%S)"

bash dev/gpjoint-check.sh
echo "FINAL6 DRIVER DONE $(date +%H:%M:%S)"
