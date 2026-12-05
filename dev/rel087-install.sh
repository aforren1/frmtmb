#!/usr/bin/env bash
# Install the release worktree into rellib-r26: roxygenise core, install
# it, install the eight extensions in dependency order, then roxygenise
# the extensions against the full library and reinstall any whose man/
# moved. Every R process reads brms 2.24.0 and mice 3.20.0 from uplib-r87
# (read-only), between this library and the user library, which still
# holds brms 2.23.0: roxygen inherits brms docs, so it must see 2.24.0.
# At 0.85.0 frmtmb.sample's roxygen ran before the other extensions were
# installed, so a cross-package link in frmtmb-draws-deprecated.Rd
# resolved otherwise (dev/rel085-log.md). frmtmb.learn imports
# frmtmb.eam; frmtmb.sample suggests eam, latent, ode and survival, so
# they go first. drmTMB is copied once from rellib-r25, so the gated
# drmTMB file does not skip. Adapted from dev/rel086-install.sh.
#
#   bash dev/rel087-install.sh <lib>          # core and all eight
#   bash dev/rel087-install.sh <lib> core     # core only, no roxygen
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-env.sh
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel087
LIB=${1:?library}
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export R_LIBS="$LIB;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export REL087_LIB="$LIB"
# the one library this consolidation may install into
case "$LIB" in *rellib-r26) ;; *) echo "only rellib-r26 is writable here"; exit 1;; esac
mkdir -p "$LIB"
if [ ! -d "$LIB/drmTMB" ]; then
  cp -r C:/Users/adf44/source/r/rellib-r25/drmTMB "$LIB/"
fi
inst() {
  echo "== INSTALL $1 $(date +%T)"
  "$R" CMD INSTALL --library="$LIB" --no-multiarch "$2" 2>&1 |
    grep -E 'DONE|ERROR|Error|WARN' | head -8
}
EXT="frmtmb.eam frmtmb.latent frmtmb.ode frmtmb.survival frmtmb.spatial
     frmtmb.coupling frmtmb.sample frmtmb.learn"
if [ "${2:-all}" = core ]; then
  inst frmtmb "$ROOT"
  exit 0
fi
"$RS" "$ROOT/dev/rel087-rox.R" frmtmb 2>&1 | grep -vE '^(Writing|Loading|ℹ|i Loading)' | tail -15
inst frmtmb "$ROOT"
for p in $EXT; do
  inst "$p" "$ROOT/extensions/$p"
done
before=$(cd "$ROOT" && for p in $EXT; do git hash-object extensions/$p/man/*.Rd extensions/$p/NAMESPACE; done | sha256sum)
"$RS" "$ROOT/dev/rel087-rox.R" $EXT 2>&1 | grep -E '^== rox|ROX DONE|Error|Warn|Writing|Deleting'
# roxygen writes frmtmb-draws-deprecated.Rd with gratia::posterior_samples()'s
# usage when gratia is installed (brms 2.23.0 and 2.24.0 share the generic
# posterior_samples(x, pars = NA, ...)), so the tracked text is kept
dd=extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd
if ! cmp -s <(git -C "$ROOT" show 51f65ffe:$dd) <(tr -d '\r' < "$ROOT/$dd"); then
  git -C "$ROOT" show 51f65ffe:$dd | sed 's/$/\r/' > "$ROOT/$dd"; echo "restored $dd"
fi
after=$(cd "$ROOT" && for p in $EXT; do git hash-object extensions/$p/man/*.Rd extensions/$p/NAMESPACE; done | sha256sum)
# roxygen ran after the extensions were installed: where it moved a
# file, every extension is installed again, so the installed help is the
# tracked one
if [ "$before" != "$after" ]; then
  echo "extension man/ or NAMESPACE CHANGED by roxygen; installing again"
  for p in $EXT; do inst "$p" "$ROOT/extensions/$p"; done
else
  echo "extension man/ and NAMESPACE unchanged by roxygen"
fi
"$RS" "$ROOT/dev/rel087-libcheck.R"
echo "INSTALL DONE"
