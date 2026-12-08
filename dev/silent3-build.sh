#!/usr/bin/env bash
# Roxygenise and install core, then the named extensions, into the lane
# library, one R process at a time. Usage: silent3-build.sh [ext ...]
set -u
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RCMD="/c/Program Files/R/R-4.6.1/bin/R.exe"
LIB="C:/Users/adf44/source/r/wt-silent3-lib"
WT="C:/Users/adf44/source/r/frmtmb-wt-silent3"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
SAMPLE_RD="$WT/extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd"
cp "$SAMPLE_RD" "$WT/dev/silent3-sample-rd.bak"
"$R" "$WT/dev/silent3-roxy.R" core || { echo "BUILD roxy core failed"; exit 1; }
"$RCMD" CMD INSTALL --library="$LIB" --no-multiarch "$WT" || { echo "BUILD install core failed"; exit 1; }
for e in "$@"; do
  # roxygen 8.1.2 rewrites the version line, and with LF endings
  cp "$WT/extensions/$e/DESCRIPTION" "$WT/dev/silent3-desc.bak"
  "$R" "$WT/dev/silent3-roxy.R" "$e" || { echo "BUILD roxy $e failed"; exit 1; }
  cp "$WT/dev/silent3-desc.bak" "$WT/extensions/$e/DESCRIPTION"
  rm -f "$WT/dev/silent3-desc.bak"
  "$RCMD" CMD INSTALL --library="$LIB" --no-multiarch "$WT/extensions/$e" || { echo "BUILD install $e failed"; exit 1; }
done
cmp -s "$SAMPLE_RD" "$WT/dev/silent3-sample-rd.bak" || { cp "$WT/dev/silent3-sample-rd.bak" "$SAMPLE_RD"; echo "restored sample Rd"; }
rm -f "$WT/dev/silent3-sample-rd.bak"
echo "BUILD done"
