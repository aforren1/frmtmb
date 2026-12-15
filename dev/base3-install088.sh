#!/usr/bin/env bash
# Installs frmtmb 0.88.0 (bb39de74) and its eight extensions into the lane
# library, resolving RTMB 3.0 and TMB 1.9.27 from rellib-r31 (read-only).
#   bash dev/base3-install088.sh <commit> <empty scratch dir outside the worktree>
# Run from the worktree root. Extracts `git archive <commit>` into the
# scratch dir and installs from there; the log records the commit, the
# source path and each package's version. One R process at a time.
set -u
commit="$1"; src="$2"
lib=C:/Users/adf44/source/r/wt-base3-lib
export R_LIBS="$lib;C:/Users/adf44/source/r/rellib-r31;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
mkdir -p "$src"
GIT_OPTIONAL_LOCKS=0 git archive "$commit" | tar -x -C "$src" || exit 1
echo "source: git archive of $(GIT_OPTIONAL_LOCKS=0 git log -1 --format='%H %s' "$commit")"
echo "source tree: $src"
for p in . extensions/frmtmb.eam extensions/frmtmb.coupling extensions/frmtmb.latent \
         extensions/frmtmb.learn extensions/frmtmb.ode extensions/frmtmb.sample \
         extensions/frmtmb.spatial extensions/frmtmb.survival; do
  echo "== $p $(grep -E '^(Package|Version):' "$src/$p/DESCRIPTION" | tr '\n' ' ') $(date +%T)"
  "$R" CMD INSTALL --library="$lib" --no-multiarch "$src/$p" 2>&1 | tail -n 3
done
echo "INSTALL088 DONE $(date +%T)"
