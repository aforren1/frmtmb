#!/usr/bin/env bash
# Lane ordmix (round of 2026-11-30): R CMD build and R CMD check --as-cran of core, inside
# dev/ordmix-r86-check/, against the lane library, then rellib-r23, then
# the user library (lane-env-r086.md, deliverable 5).
#   bash dev/ordmix-r86-check.sh
set -u
: "${TMP:?TMP is unset}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/dev/ordmix-r86-check"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
PANDOC="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
TEX="/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows"
export PATH="$PANDOC:$TEX:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export R_LIBS="C:/Users/adf44/source/r/wt-ordmix-lib;C:/Users/adf44/source/r/rellib-r23;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT"
"$R" CMD build "$ROOT" > build.log 2>&1 || {
  tail -20 build.log; exit 1; }
tb=$(ls frmtmb_*.tar.gz)
"$R" CMD check --as-cran "$tb" > check.log 2>&1 || true
grep -E "^Status|ERROR|WARNING|NOTE" check.log | head -40
