#!/usr/bin/env bash
# Lane ppout: R CMD check --as-cran of core and frmtmb.sample, built and
# checked in dev/ppout-check/, against the lane library, brms 2.24.0,
# the base build and the user library.
# Usage: nohup bash dev/ppout-check.sh > dev/ppout-out/check.log 2>&1 &
# The final line is "PPOUT CHECK DONE".
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-ppout
CK=$WT/dev/ppout-check
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
RT=/c/rtools45
PANDOC="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
TEX=/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows
export PATH="$PANDOC:$TEX:$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export RSTUDIO_PANDOC="C:\\Program Files\\RStudio\\resources\\app\\bin\\quarto\\bin\\tools"
export R_LIBS="C:/Users/adf44/source/r/wt-ppout-lib;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export NOT_CRAN=true
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$WT/dev/stan-cache
echo "PPOUT CHECK START $(date)"
rm -rf "$CK"; mkdir -p "$CK"
cd "$CK" || exit 1
for p in "$WT" "$WT/extensions/frmtmb.sample"; do
  echo "===== CHECK $p"
  rm -f ./*.tar.gz
  "$R" CMD build "$p"
  tgz=$(ls -t ./*.tar.gz 2>/dev/null | head -1)
  if [ -n "$tgz" ]; then
    "$R" CMD check --as-cran "$tgz"
  else
    echo "NO TARBALL BUILT for $p"
  fi
done
grep -h "^Status:" "$CK"/*.Rcheck/00check.log
echo "PPOUT CHECK DONE $(date)"
