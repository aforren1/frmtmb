#!/usr/bin/env bash
# Lane cox: roxygenise and install the named packages (core first) into
# the lane library. bash dev/cox-install.sh core frmtmb.survival ...
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-cox
LIB=C:/Users/adf44/source/r/wt-cox-lib
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25;C:/Users/adf44/AppData/Local/R/win-library/4.6"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
cd "$ROOT"
for p in "$@"; do
  if [ "$p" = core ]; then d="$ROOT"; else d="$ROOT/extensions/$p"; fi
  "$RS" dev/cox-roxy.R "$d" || { echo "ROXY FAIL $p"; exit 1; }
  "$R" CMD INSTALL --library="$LIB" --no-multiarch "$d" || { echo "INSTALL FAIL $p"; exit 1; }
  echo "INSTALLED $p"
done
echo "ALL DONE"
