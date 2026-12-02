#!/usr/bin/env bash
# Install the release worktree into rellib-r25: roxygenise core, install
# it, install the eight extensions in dependency order, then roxygenise
# the extensions against the full library and reinstall any whose man/
# moved. At 0.85.0 frmtmb.sample's roxygen ran before the other
# extensions were installed, so a cross-package link in
# frmtmb-draws-deprecated.Rd resolved otherwise (dev/rel085-log.md). No
# lane of this round changed an extension. frmtmb.learn imports
# frmtmb.eam; frmtmb.sample suggests eam, latent, ode and survival, so
# they go first. drmTMB is copied once from rellib-r24, so the gated
# drmTMB file does not skip. Adapted from dev/rel085-install.sh.
#
#   bash dev/rel086-install.sh <lib>          # core and all eight
#   bash dev/rel086-install.sh <lib> core     # core only, no roxygen
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel086/dev/rel086-env.sh
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel086
LIB=${1:?library}
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export R_LIBS="$LIB;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export REL086_LIB="$LIB"
# the one library this consolidation may install into
case "$LIB" in *rellib-r25) ;; *) echo "only rellib-r25 is writable here"; exit 1;; esac
mkdir -p "$LIB"
if [ ! -d "$LIB/drmTMB" ]; then
  cp -r C:/Users/adf44/source/r/rellib-r24/drmTMB "$LIB/"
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
"$RS" "$ROOT/dev/rel086-rox.R" frmtmb 2>&1 | grep -vE '^(Writing|Loading|ℹ|i Loading)' | tail -15
inst frmtmb "$ROOT"
for p in $EXT; do
  inst "$p" "$ROOT/extensions/$p"
done
before=$(cd "$ROOT" && for p in $EXT; do git hash-object extensions/$p/man/*.Rd extensions/$p/NAMESPACE; done | sha256sum)
"$RS" "$ROOT/dev/rel086-rox.R" $EXT 2>&1 | grep -E '^== rox|ROX DONE|Error|Warn|Writing|Deleting'
lst=$(bash "$ROOT/dev/rel086-list.sh" "$ROOT")
for p in $EXT; do
  m=$(printf '%s\n' "$lst" | grep -E "extensions/$p/(man/|NAMESPACE)" || true)
  if [ -n "$m" ]; then echo "MOVED by roxygen: $m"; inst "$p" "$ROOT/extensions/$p"; fi
done
after=$(cd "$ROOT" && for p in $EXT; do git hash-object extensions/$p/man/*.Rd extensions/$p/NAMESPACE; done | sha256sum)
[ "$before" = "$after" ] && echo "extension man/ and NAMESPACE unchanged by roxygen" || echo "extension man/ or NAMESPACE CHANGED by roxygen"
"$RS" "$ROOT/dev/rel086-libcheck.R"
echo "INSTALL DONE"
