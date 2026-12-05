#!/usr/bin/env bash
# Lane cox: R CMD check --as-cran of frmtmb.eam (its new refit() test).
#   nohup bash dev/cox-driver3.sh > dev/cox-out/driver3.log 2>&1 &
# Last line "COX DRIVER3 DONE".
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-cox
cd "$ROOT"
OUT="$ROOT/dev/cox-out/drv3"
rm -rf "$OUT"; mkdir -p "$OUT"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export NOT_CRAN=true
: "${TMP:?TMP is unset}"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
echo "start $(date)"
CK="$ROOT/dev/cox-check"
rm -rf "$CK"; mkdir -p "$CK"
export R_LIBS="C:/Users/adf44/source/r/wt-cox-lib;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
p=frmtmb.eam
( cd "$CK" && "$R" CMD build "$ROOT/extensions/$p" > "$OUT/D-$p-build.txt" 2>&1
  tgz=$(ls -t "$CK"/"$p"_*.tar.gz 2>/dev/null | head -1)
  if [ -n "$tgz" ]; then
    "$R" CMD check --as-cran "$tgz" > "$OUT/D-$p-check.txt" 2>&1
  else
    echo "NO TARBALL" > "$OUT/D-$p-check.txt"
  fi )
echo "$p: $(grep -a "^Status" "$OUT/D-$p-check.txt" | tail -1)"
echo "COX DRIVER3 DONE"
