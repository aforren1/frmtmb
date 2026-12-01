#!/usr/bin/env bash
# Lane quadanchor: the runs of dev/quadanchor-sweep.sh lib after1 that
# were stopped (ALPHAX under OpenBLAS, WEAK under ref and 0.3.26), with
# the exact integrals at rel.tol 1e-9 (QA_EXACT_TOL). Two R processes.
#   bash dev/quadanchor-sweep2.sh <lib|base> <tag>
set -u
ARM="$1"; TAG="$2"
cd C:/Users/adf44/source/r/frmtmb-wt-quadanchor
export QA_EXACT_TOL=1e-9
run1() {
  bash dev/quadanchor-run.sh "$1" "sw-$TAG-$1-$2" \
    dev/quadanchor-probe.R "$ARM" "$2" 0:20
}
( run1 0.3.32 alphax; run1 ref weak ) &
( run1 0.3.26 alphax; run1 0.3.26 weak ) &
wait
echo SWEEP DONE
