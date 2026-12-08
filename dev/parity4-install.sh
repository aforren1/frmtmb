#!/bin/bash
# roxygenise and install core (and the extensions named as arguments)
# into the lane library, one R process at a time
set -u
WT=/c/Users/adf44/source/r/frmtmb-wt-parity4
LIB=C:/Users/adf44/source/r/wt-parity4-lib
R="/c/Program Files/R/R-4.6.1/bin"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
cd "$WT" || exit 1
SAMPLE_RD=extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd
cp "$SAMPLE_RD" dev/parity4-out/draws-deprecated.Rd.keep
"$R/Rscript.exe" dev/parity4-rox.R || exit 1
"$R/R.exe" CMD INSTALL --library="$LIB" --no-multiarch "$WT" || exit 1
for ext in "$@"; do
  # roxygen 8.1.2 rewrites Config/roxygen2/version (and the line
  # endings) of an extension's DESCRIPTION; that is not this lane's
  cp "$WT/extensions/$ext/DESCRIPTION" dev/parity4-out/DESCRIPTION.keep
  "$R/Rscript.exe" dev/parity4-rox.R "$WT/extensions/$ext" || exit 1
  cp dev/parity4-out/DESCRIPTION.keep "$WT/extensions/$ext/DESCRIPTION"
  "$R/R.exe" CMD INSTALL --library="$LIB" --no-multiarch "$WT/extensions/$ext" || exit 1
done
if ! cmp -s "$SAMPLE_RD" dev/parity4-out/draws-deprecated.Rd.keep; then
  cp dev/parity4-out/draws-deprecated.Rd.keep "$SAMPLE_RD"
  echo "restored $SAMPLE_RD"
fi
echo "INSTALL DONE"
