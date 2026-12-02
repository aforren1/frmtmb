#!/usr/bin/env bash
# The brief's merge steps 7 and 9 that are text edits: the core version,
# and the release run scripts pointed at rellib-r25. No lane changed an
# extension's code or DESCRIPTION (dev/rel086-log/lists/rel086-after.txt
# lists no extensions/ path), so no extension is bumped. Rerunnable: each
# edit reads "already applied" once done. CRLF is kept: every pattern
# stops before the end of its line. codemeta.json is regenerated after
# this (dev/release/checklist.md, step 3). Adapted from
# dev/rel085-release-fix.sh.
#
#   bash dev/rel086-release-fix.sh
set -euo pipefail
REL=/c/Users/adf44/source/r/frmtmb-wt-rel086
cd "$REL"
ed1() {  # file, old, new
  if grep -qF -- "$3" "$1"; then echo "already applied: $1: $3"
  elif grep -qF -- "$2" "$1"; then
    perl -pi -e 'BEGIN { ($o, $n) = (shift, shift) } s/\Q$o\E/$n/' "$2" "$3" "$1"
    grep -qF -- "$3" "$1" || { echo "FAILED $1"; exit 1; }
    echo "applied: $1: $2 -> $3"
  else echo "NOT FOUND in $1: $2"; exit 1; fi
}
ed1 DESCRIPTION "Version: 0.85.0" "Version: 0.86.0"
ed1 dev/release/run-tests.R 'LIB <- "C:/Users/adf44/source/r/rellib-r24"' 'LIB <- "C:/Users/adf44/source/r/rellib-r25"'
ed1 dev/release/run-session.R 'LIB <- "C:/Users/adf44/source/r/rellib-r24"' 'LIB <- "C:/Users/adf44/source/r/rellib-r25"'
echo "RELEASE FIX DONE"
