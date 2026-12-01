#!/usr/bin/env bash
# R CMD build and R CMD check --as-cran, one package at a time, for the
# packages named, at 0.85.0: core and the packages whose code or
# DESCRIPTION changed (frmtmb.spatial, frmtmb.sample, frmtmb.ode,
# frmtmb.survival). Built WITH vignettes and
# checked WITH the manual (dev/release/run-check.ps1 says why). Scratch
# lives in dev/rel085-check/<pkg>/; the check logs are the evidence.
# Adapted from dev/rel084-check.sh; every tarball is passed by its
# absolute path under this tree, so no process is matched by its name.
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/rel085-env.sh
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel085
OUT=$ROOT/dev/rel085-check
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
export R_LIBS="${REL085_CHECK_LIB:-C:/Users/adf44/source/r/rellib-r24};C:/Users/adf44/AppData/Local/R/win-library/4.6"
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export RSTUDIO_PANDOC="C:\\Program Files\\RStudio\\resources\\app\\bin\\quarto\\bin\\tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
: "${TMP:?TMP is unset}"
# a tree with test leftovers is not clean: R CMD build would ship them
# (the surface review's process note: testthat-problems.rds is not in
# .Rbuildignore)
stray=$(cd "$ROOT" && find . -path ./dev -prune -o \( -name "testthat-problems.rds" \
  -o -name "_problems" -o -name "Rplots.pdf" -o -name "*.Rcheck" \) -print)
if [ -n "$stray" ]; then echo "STRAY FILES, not building:"; echo "$stray"; exit 1; fi
for p in "$@"; do
  src=$ROOT; [ "$p" = frmtmb ] || src=$ROOT/extensions/$p
  d=$OUT/$p; rm -rf "$d"; mkdir -p "$d"; cd "$d" || exit 1
  echo "== $p build $(date +%T)"
  "$R" CMD build "$src" > build.log 2>&1
  tgz=$(ls -t ${p}_*.tar.gz 2>/dev/null | head -1)
  if [ -z "$tgz" ]; then echo "NO TARBALL for $p"; tail -5 build.log; continue; fi
  echo "== $p check $tgz $(date +%T)"
  "$R" CMD check --as-cran "$d/$tgz" > check.log 2>&1
  grep -E "^Status:" check.log || { echo "NO STATUS for $p"; tail -5 check.log; }
done
echo "CHECK DONE $(date +%T)"
