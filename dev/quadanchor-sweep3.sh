#!/usr/bin/env bash
# Lane quadanchor: item 5259's sweep on the final build, k = 0..20, three
# cases, three BLAS builds, ONE R process at a time (the lane's other
# slot runs other work), exact integrals at rel.tol 1e-9.
#   bash dev/quadanchor-sweep3.sh <lib|base> <tag>
# Logs dev/quadanchor-log/sw-<tag>-<ver>-<case>.txt
set -u
ARM="$1"; TAG="$2"
cd C:/Users/adf44/source/r/frmtmb-wt-quadanchor
export QA_EXACT_TOL=1e-9
for v in ref 0.3.32 0.3.26; do
  for c in symsmall weak alphax; do
    bash dev/quadanchor-run.sh "$v" "sw-$TAG-$v-$c" \
      dev/quadanchor-probe.R "$ARM" "$c" 0:20
  done
done
echo SWEEP DONE
