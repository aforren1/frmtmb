#!/usr/bin/env bash
# Lane slopecenter, fix round 1: OpenBLAS 0.3.26 and 0.3.32 (LAPACK
# routed too) on the changed test files and the ulp draws, one R at a
# time beside the build script's own.
# Usage: bash dev/slopecenter-obrun.sh <tag>
tag=$1
cd /c/Users/adf44/source/r/frmtmb-wt-slopecenter || exit 1
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > dev/slopecenter-log/ob$v-build-$tag.log 2>&1
  grep "Rlapack" dev/slopecenter-log/ob$v-build-$tag.log
  for f in test-slope-center.R test-autoscale.R test-predfix.R; do
    bash dev/slopecenter-ob.sh $v dev/slopecenter-log/t-$f-ob$v-$tag.log \
      dev/slopecenter-testfile.R after frmtmb tests/testthat/$f
    echo "$v $(grep RESULT dev/slopecenter-log/t-$f-ob$v-$tag.log)"
  done
  bash dev/slopecenter-ob.sh $v dev/slopecenter-log/ulp-ob$v-$tag.log \
    dev/slopecenter-ulp.R C:/Users/adf44/source/r/wt-slopecenter-lib ob$v$tag
  grep "at max" dev/slopecenter-log/ulp-ob$v-$tag.log | cut -c1-110
done
rm -rf dev/ciharden-out
echo OBRUN DONE
