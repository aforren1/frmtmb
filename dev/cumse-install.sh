#!/usr/bin/env bash
# Lane cumse: roxygenise core and install it (and, with an argument, the
# named extensions) into the lane library.
#   bash dev/cumse-install.sh [ext ...]
set -e
WT=C:/Users/adf44/source/r/frmtmb-wt-cumse
LIB=C:/Users/adf44/source/r/wt-cumse-lib
export PATH="/c/Program Files/R/R-4.6.1/bin:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6"
if [ "${1:-}" != "--ext-only" ]; then
  Rscript -e "roxygen2::roxygenise('$WT')"
  R CMD INSTALL --library="$LIB" --no-multiarch "$WT"
else
  shift
fi
for e in "$@"; do
  Rscript -e "roxygen2::roxygenise('$WT/extensions/$e')"
  R CMD INSTALL --library="$LIB" --no-multiarch "$WT/extensions/$e"
done
