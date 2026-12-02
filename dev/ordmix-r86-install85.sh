#!/usr/bin/env bash
# Lane ordmix, after the move onto 0.85.0: roxygenise core, then install
# core and the eight extensions from the worktree into the lane library,
# one R process at a time, dependencies first.
#   bash dev/ordmix-r86-install85.sh > dev/ordmix-r86-out/install85.log 2>&1
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-ordmix
LIB=C:/Users/adf44/source/r/wt-ordmix-lib
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6"
cd "$ROOT" || exit 1
"$RS" dev/ordmix-r86-roxy.R core || exit 1
cd /c/Users/adf44/source/r || exit 1
"$R" CMD INSTALL --library="$LIB" --no-multiarch frmtmb-wt-ordmix || exit 1
for e in sample eam learn coupling latent ode spatial survival; do
  "$R" CMD INSTALL --library="$LIB" --no-multiarch \
    "frmtmb-wt-ordmix/extensions/frmtmb.$e" || { echo "FAILED $e"; exit 1; }
done
echo "INSTALL85 DONE"
