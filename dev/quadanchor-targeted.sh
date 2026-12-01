#!/usr/bin/env bash
# Lane quadanchor: the test files the change reaches most directly, one
# R process at a time, on <arm> under <ver>.
#   bash dev/quadanchor-targeted.sh <ref|0.3.26|0.3.32> <lib|base> <tag>
set -u
VER="$1"; ARM="$2"; TAG="$3"
cd C:/Users/adf44/source/r/frmtmb-wt-quadanchor
for f in test-quad-anchor.R test-quad-escape-record.R \
         test-stationary-passes.R test-quadrature-defects.R \
         test-skew-normal-start.R test-optima.R test-quadrature-nested.R \
         test-refuse-pairs.R test-cdfs.R; do
  bash dev/quadanchor-test.sh "$VER" "$ARM" frmtmb "tests/testthat/$f" "$TAG"
done
bash dev/quadanchor-test.sh "$VER" "$ARM" frmtmb.latent \
  extensions/frmtmb.latent/tests/testthat/test-hmm-stationary.R "$TAG"
echo TARGETED DONE
