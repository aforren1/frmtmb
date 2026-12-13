#!/usr/bin/env bash
# R CMD build + check --as-cran of frmtmb.latent from this worktree, inside
# dev/hmmst-check/, against the lane library, then rellib-r29, then the user
# library. One R process at a time.
set -u
WT=/c/Users/adf44/source/r/frmtmb-wt-hmmst
OUT=$WT/dev/hmmst-check
rm -rf "$OUT"; mkdir -p "$OUT"; cd "$OUT" || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin:/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows"
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export R_LIBS="C:/Users/adf44/source/r/wt-hmmst-lib;C:/Users/adf44/source/r/rellib-r29;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
"$R" CMD build "$WT/extensions/frmtmb.latent" > build.log 2>&1
echo "build exit $?"
tb=$(ls frmtmb.latent_*.tar.gz | head -1)
"$R" CMD check --as-cran "$tb" > check.log 2>&1
echo "check exit $?"
grep -E "^Status|WARNING|NOTE|ERROR" check.log
