#!/usr/bin/env bash
# Lane parity3: roxygenise and install core (and the extensions named as
# arguments) from this worktree into the lane's private library.
#   bash dev/parity3-install.sh [ext ...]   e.g. frmtmb.sample frmtmb.eam
set -e
WT=C:/Users/adf44/source/r/frmtmb-wt-parity3
LIB=C:/Users/adf44/source/r/wt-parity3-lib
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export R_LIBS_USER="$R_LIBS"
if [ "${SKIP_CORE:-}" != "1" ]; then
  "$RS" -e "roxygen2::roxygenise('$WT')"
  "$R" CMD INSTALL --library="$LIB" --no-multiarch "$WT"
fi
for e in "$@"; do
  "$RS" -e "roxygen2::roxygenise('$WT/extensions/$e')"
  "$R" CMD INSTALL --library="$LIB" --no-multiarch "$WT/extensions/$e"
done
