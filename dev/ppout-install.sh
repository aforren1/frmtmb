#!/bin/bash
# Lane ppout: roxygenise and install core, then the named extensions, into
# the lane library. Usage: bash dev/ppout-install.sh [ext ...]
WT=C:/Users/adf44/source/r/frmtmb-wt-ppout
LIB=C:/Users/adf44/source/r/wt-ppout-lib
R="/c/Program Files/R/R-4.6.1/bin"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25;C:/Users/adf44/AppData/Local/R/win-library/4.6"
set -e
"$R/Rscript.exe" "$WT/dev/ppout-roxy.R" "$WT"
"$R/R.exe" CMD INSTALL --library="$LIB" --no-multiarch "$WT"
for e in "$@"; do
  "$R/Rscript.exe" "$WT/dev/ppout-roxy.R" "$WT/extensions/$e"
  if [ "$e" = "frmtmb.sample" ]; then
    # roxygen writes posterior_samples()'s usage from whichever package
    # owns the active generic in its session (gratia here); the lane does
    # not touch that topic, so it keeps the tracked text
    f=extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd
    (cd "$WT" && GIT_OPTIONAL_LOCKS=0 git show "HEAD:$f" > "$f")
  fi
  "$R/R.exe" CMD INSTALL --library="$LIB" --no-multiarch "$WT/extensions/$e"
done
echo "INSTALL DONE"
