#!/usr/bin/env bash
# The brief's merge steps 6 and 8 that are text edits: versions and
# floors in the DESCRIPTION files, and the release run scripts pointed at
# rellib-r24. Rerunnable: each edit reads "already applied" once done.
# CRLF is kept: every pattern stops before the end of its line. The NEWS
# sections are written by dev/rel085-news.R; codemeta.json is regenerated
# after this (dev/release/checklist.md, step 3).
#
#   bash dev/rel085-release-fix.sh
set -euo pipefail
REL=/c/Users/adf44/source/r/frmtmb-wt-rel085
cd "$REL"
ed1() {  # file, old, new
  if grep -qF -- "$3" "$1"; then echo "already applied: $1: $3"
  elif grep -qF -- "$2" "$1"; then
    perl -pi -e 'BEGIN { ($o, $n) = (shift, shift) } s/\Q$o\E/$n/' "$2" "$3" "$1"
    grep -qF -- "$3" "$1" || { echo "FAILED $1"; exit 1; }
    echo "applied: $1: $2 -> $3"
  else echo "NOT FOUND in $1: $2"; exit 1; fi
}
ed1 DESCRIPTION "Version: 0.84.0" "Version: 0.85.0"
# tests read the new shape of ranef() and coef() (lane parity3); spatial
# also drops car()'s condsd slot: patch bumps, floor 0.85.0
ed1 extensions/frmtmb.spatial/DESCRIPTION "Version: 0.5.0" "Version: 0.5.1"
ed1 extensions/frmtmb.spatial/DESCRIPTION "frmtmb (>= 0.83.0)" "frmtmb (>= 0.85.0)"
ed1 extensions/frmtmb.sample/DESCRIPTION "Version: 0.30.0" "Version: 0.30.1"
ed1 extensions/frmtmb.sample/DESCRIPTION "frmtmb (>= 0.83.0)" "frmtmb (>= 0.85.0)"
ed1 extensions/frmtmb.ode/DESCRIPTION "Version: 0.7.4" "Version: 0.7.5"
ed1 extensions/frmtmb.ode/DESCRIPTION "frmtmb (>= 0.82.0)" "frmtmb (>= 0.85.0)"
ed1 extensions/frmtmb.survival/DESCRIPTION "Version: 0.4.0" "Version: 0.4.1"
ed1 extensions/frmtmb.survival/DESCRIPTION "frmtmb (>= 0.84.0)" "frmtmb (>= 0.85.0)"
ed1 dev/release/run-tests.R 'LIB <- "C:/Users/adf44/source/r/rellib-r23"' 'LIB <- "C:/Users/adf44/source/r/rellib-r24"'
ed1 dev/release/run-session.R 'LIB <- "C:/Users/adf44/source/r/rellib-r23"' 'LIB <- "C:/Users/adf44/source/r/rellib-r24"'
echo "RELEASE FIX DONE"
