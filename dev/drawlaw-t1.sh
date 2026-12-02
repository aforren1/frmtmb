#!/usr/bin/env bash
# Lane drawlaw: the draw test files on the lane library, and the new
# tests on the base (DRAWLAW_BASE=1), one R process at a time.
cd C:/Users/adf44/source/r/frmtmb-wt-drawlaw || exit 1
for f in test-predict-draw-edge.R test-gr-by.R; do
  bash dev/drawlaw-run.sh dev/drawlaw-out/t-${f%.R}-lane.txt \
    dev/drawlaw-run-tests.R frmtmb tests/testthat/$f
done
for f in test-predict-draw-check.R test-gr-by.R; do
  DRAWLAW_BASE=1 bash dev/drawlaw-run.sh dev/drawlaw-out/t-${f%.R}-base.txt \
    dev/drawlaw-run-tests.R frmtmb tests/testthat/$f
done
