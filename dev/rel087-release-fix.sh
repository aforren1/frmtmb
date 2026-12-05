#!/usr/bin/env bash
# The 0.87.0 consolidation's version, floor and run-script edits
# (brief "Consolidation edits"). Core 0.87.0. An extension is bumped
# only where the merged tree changes its code, tests, NEWS or
# DESCRIPTION: a minor bump where its NEWS has a BREAKING item
# (frmtmb.eam, frmtmb.latent, frmtmb.sample, frmtmb.survival), and each of
# those four needs the new core (eam's test-gddm-refit.R, latent's
# test-mixture-mvn-weight-se.R, sample's pp_output_*() calls and ordbeta()
# fits, survival's refit() test), so its floor is frmtmb 0.87.0.
# Suggests gets brms (>= 2.24.0) where a test asserts brms 2.24.0's
# behavior without a version skip: core, frmtmb.sample, frmtmb.survival.
# mice keeps no floor: the one mice 3.20.0 assertion skips below it.
# The release run scripts name rellib-r26; brms 2.24.0 is reached through
# FRMTMB_RELLIB, never hard-coded. Rerunnable: each edit reads "already
# applied" once done. CRLF is kept: every pattern stops before the end
# of its line. Adapted from dev/rel086-release-fix.sh.
#
#   bash dev/rel087-release-fix.sh
set -euo pipefail
REL=/c/Users/adf44/source/r/frmtmb-wt-rel087
cd "$REL"
ed1() {  # file, old, new
  if grep -qF -- "$3" "$1"; then echo "already applied: $1: $3"
  elif [ "$(grep -cF -- "$2" "$1")" = 1 ]; then
    perl -pi -e 'BEGIN { ($o, $n) = (shift, shift) } s/\Q$o\E/$n/' "$2" "$3" "$1"
    grep -qF -- "$3" "$1" || { echo "FAILED $1"; exit 1; }
    echo "applied: $1: $2 -> $3"
  else echo "NOT FOUND ONCE in $1: $2"; exit 1; fi
}
X=extensions
ed1 DESCRIPTION "Version: 0.86.0" "Version: 0.87.0"
ed1 DESCRIPTION "    brms," "    brms (>= 2.24.0),"
ed1 $X/frmtmb.sample/DESCRIPTION "Version: 0.30.1" "Version: 0.31.0"
ed1 $X/frmtmb.sample/DESCRIPTION "frmtmb (>= 0.85.0)" "frmtmb (>= 0.87.0)"
ed1 $X/frmtmb.sample/DESCRIPTION "    brms," "    brms (>= 2.24.0),"
ed1 $X/frmtmb.survival/DESCRIPTION "Version: 0.4.1" "Version: 0.5.0"
ed1 $X/frmtmb.survival/DESCRIPTION "frmtmb (>= 0.85.0)" "frmtmb (>= 0.87.0)"
ed1 $X/frmtmb.survival/DESCRIPTION "    brms," "    brms (>= 2.24.0),"
ed1 $X/frmtmb.eam/DESCRIPTION "Version: 0.14.0" "Version: 0.15.0"
ed1 $X/frmtmb.eam/DESCRIPTION "frmtmb (>= 0.84.0)" "frmtmb (>= 0.87.0)"
ed1 $X/frmtmb.latent/DESCRIPTION "Version: 0.7.5" "Version: 0.8.0"
ed1 $X/frmtmb.latent/DESCRIPTION "frmtmb (>= 0.83.0)" "frmtmb (>= 0.87.0)"
ed1 dev/release/run-tests.R 'LIB <- "C:/Users/adf44/source/r/rellib-r25"' 'LIB <- "C:/Users/adf44/source/r/rellib-r26"'
ed1 dev/release/run-session.R 'LIB <- "C:/Users/adf44/source/r/rellib-r25"' 'LIB <- "C:/Users/adf44/source/r/rellib-r26"'
echo "RELEASE FIX DONE"
