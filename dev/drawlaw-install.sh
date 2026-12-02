#!/usr/bin/env bash
# Lane drawlaw: roxygenise core and install it (and any extensions named)
# into the lane library only.
#   bash dev/drawlaw-install.sh [extension ...]
set -u
ROOT=C:/Users/adf44/source/r/frmtmb-wt-drawlaw
LIB=${DRAWLAW_LIB:-C:/Users/adf44/source/r/wt-drawlaw-lib}
cd "$ROOT" || exit 1
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
"$RS" dev/drawlaw-roxy.R "$ROOT" || exit 1
"$R" CMD INSTALL --library="$LIB" --no-multiarch "$ROOT" || exit 1
for e in "$@"; do
  "$R" CMD INSTALL --library="$LIB" --no-multiarch "$ROOT/extensions/$e" ||
    exit 1
done
echo INSTALLED
