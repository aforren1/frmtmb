#!/usr/bin/env bash
# Lane gp: roxygenise and install core, then install the eight extensions
# from this tree (unchanged by the lane, so not roxygenised), siblings
# before their dependents, into the lane library.
# Usage: bash dev/gp-install-all.sh <log>
WT=C:/Users/adf44/source/r/frmtmb-wt-gp
LIB=C:/Users/adf44/source/r/wt-gp-lib
log=$1
bash $WT/dev/gp-install.sh $WT $log
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6"
for p in sample eam learn coupling latent ode spatial survival; do
  "/c/Program Files/R/R-4.6.1/bin/R.exe" CMD INSTALL --library=$LIB --no-multiarch $WT/extensions/frmtmb.$p >> $log 2>&1
  echo "INSTALL frmtmb.$p EXIT $?" >> $log
done
