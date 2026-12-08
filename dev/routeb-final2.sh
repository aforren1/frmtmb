#!/usr/bin/env bash
# Lane routeb, after the review of 2026-12-07: the final pass again, at
# most two R processes at once. Install; the lane arm of the reference
# sets and the grids again (tag m3), each row against build i7 (tag m2)
# and the grids against 0.88.0 (tag m1); the ulp draws and the clamp
# fixture's draws; OpenBLAS 0.3.26 and 0.3.32 with LAPACK routed on the
# changed and reached test files and the draws; every suite one file per
# process; the drmTMB-gated file; every suite in one session three ways;
# R CMD check --as-cran of core.
# Usage: nohup bash dev/routeb-final2.sh <tag> > dev/routeb-log/final2-<tag>.log 2>&1 &
tag=$1
WT=/c/Users/adf44/source/r/frmtmb-wt-routeb
LIB=C:/Users/adf44/source/r/wt-routeb-lib
cd "$WT" || exit 1
L=dev/routeb-log
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R() { bash dev/routeb-r.sh "$@"; }
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
echo "START $(date)"
out=$(bash dev/routeb-install.sh $tag)
echo "$out"
case "$out" in *"exit 0"*) ;; *) echo "RUN FAILED at install"; exit 1;; esac
grep -q "ROX DONE" $L/rox-$tag.log || { echo "RUN FAILED at roxygen"; exit 1; }
# the lane arm again (m3), against i7 (m2) row by row and 0.88.0 (m1)
bash dev/routeb-refrun.sh m3 lib > $L/refrun-m3-lib.log 2>&1 &
for spec in "calib gau" "calib pois" "calib2 gau" "calib2 pois" "sweep gau" "lane gau"; do
  set -- $spec
  rm -f $L/grid-$1-$2-lib-m3.tsv
  R $L/grid-$1-$2-lib-m3.log dev/routeb-grid.R lib $L/grid-$1-$2-lib-m3.tsv $1 $2
done
wait
echo "REF $(tail -n 1 $L/refrun-m3-lib.log)"
for set in bnd smooth prior oos; do
  R $L/rowcmp-ms-$set-m3.txt dev/routeb-rowcmp.R $L/ms-$set-lib-m2.tsv $L/ms-$set-lib-m3.tsv
  echo "ROWCMP i7 -> this build, $set: $(grep '^rows' $L/rowcmp-ms-$set-m3.txt)"
  R $L/mssum-$set-m3.txt dev/routeb-mssum.R $set m1:r27 m1:r28 m3:lib
  sed -n 2,4p $L/mssum-$set-m3.txt
done
for spec in "calib gau" "calib pois" "calib2 gau" "calib2 pois" "sweep gau" "lane gau"; do
  set -- $spec
  R $L/rowcmp-grid-$1-$2-m3.txt dev/routeb-rowcmp.R $L/grid-$1-$2-lib-m2.tsv $L/grid-$1-$2-lib-m3.tsv
  echo "ROWCMP i7 -> this build, grid $1 $2: $(grep '^rows' $L/rowcmp-grid-$1-$2-m3.txt)"
  R $L/gridcmp-$1-$2-m3.txt dev/routeb-gridcmp.R $L/grid-$1-$2-r28-m1.tsv $L/grid-$1-$2-lib-m3.tsv
  echo "GRIDCMP 0.88.0 -> this build $1 $2: $(head -n 1 $L/gridcmp-$1-$2-m3.txt)"
done
echo "MEASURE DONE $(date)"
bash dev/routeb-ulprun.sh $tag lib > $L/ulprun-$tag.log 2>&1
echo "ULP $(tail -n 1 $L/ulprun-$tag.log)"
R $L/clampulp-$tag.log dev/routeb-clampulp.R 0:20
echo "CLAMP ULP $(grep -c 'pre-fit boundary TRUE centered 148 user 23.19 clamp 70.71 | fit boundary route FALSE | W \[\]' $L/clampulp-$tag.log) of 21"
# OpenBLAS, LAPACK routed, 4 threads as on the runners
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $L/ob$v-build-$tag.log 2>&1
  echo "OB $v build exit $?"
  ROB="$WT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe"
  for f in test-slope-center.R test-autoscale.R test-ranef-centered.R test-se-reparam-reml.R test-grad-verdict.R test-diagnostics-ux.R; do
    (
      export NOT_CRAN=true OPENBLAS_NUM_THREADS=4
      export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
      export FRMTMB_STAN_CACHE=$WT/dev/stan-cache
      export FRMTMB_RELLIB="$LIB"
      "$ROB" dev/release/run-tests.R frmtmb tests/testthat/$f > $L/t-$f-ob$v-$tag.log 2>&1
    )
    echo "OB $v $(grep RESULT $L/t-$f-ob$v-$tag.log)"
  done
  for spec in "bnd c(1,3,5)" "int 2" "stall 1" "near0 1"; do
    set -- $spec
    OPENBLAS_NUM_THREADS=4 "$ROB" dev/routeb-ulp.R lib $1 "$2" 0:20 > $L/ulp-$1-ob$v-$tag.log 2>&1
    echo "OB $v ulp $1 $(tail -n 1 $L/ulp-$1-ob$v-$tag.log)"
  done
  OPENBLAS_NUM_THREADS=4 "$ROB" dev/routeb-clampulp.R 0:20 > $L/clampulp-ob$v-$tag.log 2>&1
  echo "OB $v CLAMP ULP $(grep -c 'pre-fit boundary TRUE centered 148 user 23.19 clamp 70.71 | fit boundary route FALSE | W \[\]' $L/clampulp-ob$v-$tag.log) of 21"
done
rm -rf dev/ciharden-out
echo "OB DONE $(date)"
J=$L/jobs-$tag.txt
: > $J
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> $J; done
for d in extensions/*/; do
  p=$(basename $d)
  for f in $d/tests/testthat/test-*.R; do echo "$p ${f//\/\//\/}" >> $J; done
done
echo "JOBS $(wc -l < $J)"
(
  export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
  export FRMTMB_RELLIB="$LIB"
  bash dev/release/run-par.sh routeb-suite $J 2 > $L/suite-driver-$tag.log 2>&1
  echo "SUITE $(tail -n 1 dev/release/routeb-suite.log)"
  FRMTMB_DRMTMB_FIT_TESTS=true "$RS" dev/release/run-tests.R frmtmb \
    tests/testthat/test-drmtmb-agreement.R > $L/t-drmtmb-$tag.log 2>&1
  echo "DRMTMB $(grep RESULT $L/t-drmtmb-$tag.log)"
  bash dev/release/run-sessions.sh routeb-sessions 2 > $L/sessions-driver-$tag.log 2>&1
  echo "SESSIONS $(tail -n 1 dev/release/routeb-sessions.log)"
)
echo "TESTS DONE $(date)"
bash dev/routeb-check.sh
cp dev/routeb-check/check.log $L/check-$tag.log
rm -rf dev/routeb-check
echo "CHECK $(grep -a '^Status' $L/check-$tag.log)"
mkdir -p tests/testthat/_snaps extensions/frmtmb.sample/tests/testthat/_snaps
echo "RUN DONE $(date)"
