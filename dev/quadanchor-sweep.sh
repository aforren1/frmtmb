#!/usr/bin/env bash
# Lane quadanchor: item 5259's sweep, k = 0..20 on the three cases under
# the reference BLAS and OpenBLAS 0.3.26 and 0.3.32 (with LAPACK), two R
# processes at a time.
#   bash dev/quadanchor-sweep.sh <lib|base> <tag>
# Logs dev/quadanchor-log/sw-<tag>-<ver>-<case>.txt
set -u
ARM="$1"; TAG="$2"
cd C:/Users/adf44/source/r/frmtmb-wt-quadanchor
run1() {
  bash dev/quadanchor-run.sh "$1" "sw-$TAG-$1-$2" \
    dev/quadanchor-probe.R "$ARM" "$2" 0:20
}
(
  run1 ref alphax; run1 0.3.32 alphax; run1 0.3.26 alphax; run1 ref weak
) &
(
  run1 ref symsmall; run1 0.3.32 symsmall; run1 0.3.26 symsmall
  run1 0.3.32 weak; run1 0.3.26 weak
) &
wait
echo SWEEP DONE
