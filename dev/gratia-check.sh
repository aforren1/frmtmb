#!/usr/bin/env bash
# Lane gratia: R CMD build and R CMD check --as-cran of core, once,
# inside dev/gratia-check/, against the lane library, then rellib-r23,
# then the user library.
set -u
W=C:/Users/adf44/source/r/frmtmb-wt-gratia
C=$W/dev/gratia-check
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
PANDOC="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export RSTUDIO_PANDOC="C:\\Program Files\\RStudio\\resources\\app\\bin\\quarto\\bin\\tools"
export PATH="$PANDOC:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="C:/Users/adf44/source/r/wt-gratia-lib;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export R_PARALLEL_PORT=11873
rm -rf "$C"; mkdir -p "$C"; cd "$C" || exit 1
"$R" CMD build "$W" > build.txt 2>&1 || { echo "BUILD FAILED"; tail -20 build.txt; exit 1; }
tb=$(ls frmtmb_*.tar.gz)
"$R" CMD check --as-cran "$tb" > check.txt 2>&1
grep -a -E "^Status|WARNING|ERROR|NOTE" check.txt
