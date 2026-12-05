#!/usr/bin/env bash
# Lane ordbeta, second driver, after the fixes of the first driver's
# findings (bracket access, message template, the mixture test's SE
# warning): OpenBLAS 0.3.26 and 0.3.32 with LAPACK on test-ordbeta.R,
# then R CMD check --as-cran of core. Last line "DRIVER2 DONE".
#   nohup bash dev/ordbeta-driver2.sh > dev/ordbeta-out/driver2.log 2>&1 &
set -u
WT=/c/Users/adf44/source/r/frmtmb-wt-ordbeta
LIB=C:/Users/adf44/source/r/wt-ordbeta-lib
UP=C:/Users/adf44/source/r/uplib-r87
REL=C:/Users/adf44/source/r/rellib-r25
UL=C:/Users/adf44/AppData/Local/R/win-library/4.6
cd "$WT"
export TMP="${TMP:-C:/Users/adf44/AppData/Local/Temp}"
export TEMP="$TMP"
export NOT_CRAN=true
export FRMTMB_STAN_CACHE="$WT/dev/stan-cache"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
stamp() { echo "== $(date '+%Y-%m-%d %H:%M:%S') $*"; }

stamp "OpenBLAS"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh "$v" lapack > "dev/ordbeta-out/openblas2-$v-build.txt" 2>&1 ||
    echo "OPENBLAS BUILD FAILED $v"
  grep "to OpenBLAS" "dev/ordbeta-out/openblas2-$v-build.txt"
  RS="$WT/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
  o="dev/ordbeta-out/openblas2-$v-test-ordbeta.txt"
  OPENBLAS_NUM_THREADS=4 "$RS" dev/ordbeta-runtest.R frmtmb \
    tests/testthat/test-ordbeta.R > "$o" 2>&1
  echo "$v $(grep '^RESULT' "$o")"
done
rm -rf dev/ciharden-out

stamp "R CMD check core"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:/c/Program Files/R/R-4.6.1/bin:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;$UP;$REL;$UL"
CK="$WT/dev/ordbeta-check"
rm -rf "$CK/frmtmb.Rcheck" "$CK"/frmtmb_*.tar.gz
mkdir -p "$CK"
cd "$CK"
R CMD build "$WT" > build-core2.txt 2>&1 || echo "BUILD FAILED core"
tb=$(ls frmtmb_*.tar.gz 2>/dev/null | head -1)
R CMD check --as-cran "$tb" > check-core2.txt 2>&1
grep "^Status" check-core2.txt || tail -5 check-core2.txt
grep "^── Failure\|^── Error" frmtmb.Rcheck/tests/testthat.Rout.fail 2>/dev/null
cd "$WT"
stamp "DRIVER2 DONE"
