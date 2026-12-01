#!/usr/bin/env bash
# Lane parity3: R CMD build and R CMD check --as-cran of one package of
# this worktree, inside dev/parity3-check/<pkg>/, with the lane library
# first, then rellib-r23, then the user library.
#   bash dev/parity3-check.sh <path to package dir>
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-parity3
SRC="$1"
NAME=$(basename "$SRC")
[ "$NAME" = "frmtmb-wt-parity3" ] && NAME=frmtmb
OUT="$WT/dev/parity3-check/$NAME"
rm -rf "$OUT"; mkdir -p "$OUT"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export R_LIBS="C:/Users/adf44/source/r/wt-parity3-lib;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export R_LIBS_USER="$R_LIBS"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
cd "$OUT"
"$R" CMD build "$SRC" > build.log 2>&1 || { echo "build failed"; tail -20 build.log; exit 1; }
TB=$(ls "$NAME"_*.tar.gz)
"$R" CMD check --as-cran "$TB" > check.log 2>&1
grep -n "^Status" check.log "$NAME.Rcheck/00check.log" 2>/dev/null | head
