#!/usr/bin/env bash
# Install the release worktree into rellib-r32: roxygenise core, install
# it, install the eight extensions in dependency order, then roxygenise
# the extensions against the full library and reinstall any whose man/
# moved. Every R process reads brms 2.24.0 and mice 3.20.0 from the user
# library: roxygen inherits brms docs, so it must see 2.24.0. Core man/
# and NAMESPACE hashes before and after roxygen go to
# dev/rel090-log/rox-core-{before,after}.txt, so a lane hand edit that
# roxygen rewrites is seen.
# At 0.85.0 frmtmb.sample's roxygen ran before the other extensions were
# installed, so a cross-package link in frmtmb-draws-deprecated.Rd
# resolved otherwise (dev/rel085-log.md). frmtmb.learn imports
# frmtmb.eam; frmtmb.sample suggests eam, latent, ode and survival, so
# they go first. drmTMB is copied once from rellib-r31, so the gated
# drmTMB file does not skip. Adapted from dev/rel089-install.sh.
#
#   bash dev/rel090-install.sh <lib>          # core and all eight
#   bash dev/rel090-install.sh <lib> core     # core only, no roxygen
set -u
. C:/Users/adf44/source/r/frmtmb-wt-r90merge/dev/rel090-env.sh
ROOT=/c/Users/adf44/source/r/frmtmb-wt-r90merge
LIB=${1:?library}
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export R_LIBS="$LIB;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export REL090_LIB="$LIB"
# the one library this consolidation may install into
case "$LIB" in *rellib-r32) ;; *) echo "only rellib-r32 is writable here"; exit 1;; esac
mkdir -p "$LIB"
# CRAN's RTMB 3.0 and TMB 1.9.27 come from rellib-r31: the user library
# still holds RTMB 2.0, and the RTMB build moves corpus draws
for p in RTMB TMB drmTMB; do
  [ -d "$LIB/$p" ] || cp -r "C:/Users/adf44/source/r/rellib-r31/$p" "$LIB/"
done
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
(cd "$ROOT" && for f in man/*.Rd NAMESPACE; do echo "$(git hash-object "$f") $f"; done) > "$ROOT/dev/rel090-log/rox-core-before.txt"
"$RS" "$ROOT/dev/rel090-rox.R" frmtmb 2>&1 | grep -vE '^(Writing|Loading|ℹ|i Loading)' | tail -15
(cd "$ROOT" && for f in man/*.Rd NAMESPACE; do echo "$(git hash-object "$f") $f"; done) > "$ROOT/dev/rel090-log/rox-core-after.txt"
diff "$ROOT/dev/rel090-log/rox-core-before.txt" "$ROOT/dev/rel090-log/rox-core-after.txt" && echo "core man/ and NAMESPACE unchanged by roxygen"
inst frmtmb "$ROOT"
for p in $EXT; do
  inst "$p" "$ROOT/extensions/$p"
done
(cd "$ROOT" && for p in $EXT; do ls extensions/$p/man/*.Rd extensions/$p/NAMESPACE; done | while read -r f; do echo "$(git hash-object "$f") $f"; done) > "$ROOT/dev/rel090-log/rox-ext-before.txt"
before=$(sha256sum < "$ROOT/dev/rel090-log/rox-ext-before.txt")
"$RS" "$ROOT/dev/rel090-rox.R" $EXT 2>&1 | grep -E '^== rox|ROX DONE|Error|Warn|Writing|Deleting'
# roxygen writes frmtmb-draws-deprecated.Rd with gratia::posterior_samples()'s
# usage when gratia is installed (brms 2.23.0 and 2.24.0 share the generic
# posterior_samples(x, pars = NA, ...)), so the tracked text is kept
dd=extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd
if ! cmp -s <(git -C "$ROOT" show a7d3a6d2:$dd) <(tr -d '\r' < "$ROOT/$dd"); then
  git -C "$ROOT" show a7d3a6d2:$dd | sed 's/$/\r/' > "$ROOT/$dd"; echo "restored $dd"
fi
(cd "$ROOT" && for p in $EXT; do ls extensions/$p/man/*.Rd extensions/$p/NAMESPACE; done | while read -r f; do echo "$(git hash-object "$f") $f"; done) > "$ROOT/dev/rel090-log/rox-ext-after.txt"
after=$(sha256sum < "$ROOT/dev/rel090-log/rox-ext-after.txt")
# roxygen ran after the extensions were installed: where it moved a
# file, every extension is installed again, so the installed help is the
# tracked one
if [ "$before" != "$after" ]; then
  echo "extension man/ or NAMESPACE CHANGED by roxygen; installing again"
  for p in $EXT; do inst "$p" "$ROOT/extensions/$p"; done
else
  echo "extension man/ and NAMESPACE unchanged by roxygen"
fi
"$RS" "$ROOT/dev/rel090-libcheck.R"
echo "INSTALL DONE"
