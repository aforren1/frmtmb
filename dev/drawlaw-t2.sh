#!/usr/bin/env bash
# Lane drawlaw: test-predict-draw-check.R on the lane library and on the
# base (DRAWLAW_BASE=1), one R process at a time.
cd C:/Users/adf44/source/r/frmtmb-wt-drawlaw || exit 1
f=test-predict-draw-check.R
bash dev/drawlaw-run.sh dev/drawlaw-out/t-${f%.R}-lane.txt \
  dev/drawlaw-run-tests.R frmtmb tests/testthat/$f
DRAWLAW_BASE=1 bash dev/drawlaw-run.sh dev/drawlaw-out/t-${f%.R}-base.txt \
  dev/drawlaw-run-tests.R frmtmb tests/testthat/$f
