#!/usr/bin/env bash
# Roxygenise and install core (and the extensions named as arguments)
# into the lane library. One R process at a time.
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-compoisk
LIB=C:/Users/adf44/source/r/wt-compoisk-lib
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
"$RS" "$WT/dev/compoisk-rox.R" "$WT" || exit 1
"$R" CMD INSTALL --library="$LIB" --no-multiarch "$WT" || exit 1
for e in "$@"; do
  "$RS" "$WT/dev/compoisk-rox.R" "$WT/extensions/$e" || exit 1
  "$R" CMD INSTALL --library="$LIB" --no-multiarch "$WT/extensions/$e" || exit 1
done
echo "INSTALL DONE"
