#!/usr/bin/env bash
# Lane seremeas: roxygenise and install core (and the named extensions)
# from the worktree into the lane's private library, one R process at a
# time.
#   bash dev/seremeas-install.sh [ext ...]
set -e
WT=/c/Users/adf44/source/r/frmtmb-wt-seremeas
LIB=C:/Users/adf44/source/r/wt-seremeas-lib
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
R="/c/Program Files/R/R-4.6.1/bin"
DRM=$WT/extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd
"$R/Rscript.exe" $WT/dev/seremeas-roxy.R C:/Users/adf44/source/r/frmtmb-wt-seremeas
"$R/R.exe" CMD INSTALL --library=$LIB --no-multiarch $WT
for e in "$@"; do
  "$R/Rscript.exe" $WT/dev/seremeas-roxy.R C:/Users/adf44/source/r/frmtmb-wt-seremeas/extensions/$e
  "$R/R.exe" CMD INSTALL --library=$LIB --no-multiarch $WT/extensions/$e
done
cd $WT && GIT_OPTIONAL_LOCKS=0 git status --short -- extensions/frmtmb.sample/man || true
echo INSTALL done
