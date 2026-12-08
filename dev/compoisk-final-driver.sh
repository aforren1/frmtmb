#!/usr/bin/env bash
# Lane compoisk, final pass: every test file of core and of the eight
# extensions, one R process each, gated, two at a time, on the lane
# library (job list built from the test directories at run time); the
# sessions of every suite (dev/release/run-sessions.sh, two at a time);
# the COM-Poisson files under OpenBLAS 0.3.26 and 0.3.32 with LAPACK;
# R CMD check --as-cran of frmtmb in dev/compoisk-check/.
#
#   nohup bash dev/compoisk-final-driver.sh > dev/compoisk-out/final-driver.txt 2>&1 &
#
# The last line is "COMPOISK FINAL DONE".
set -u
ROOT=C:/Users/adf44/source/r/frmtmb-wt-compoisk
cd "$ROOT"
O="$ROOT/dev/compoisk-out"
LIB=C:/Users/adf44/source/r/wt-compoisk-lib
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true COMPOISK_ARM=after
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
echo "START $(date)"

# phase 0: the measurements on the final build, two queues
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
p0a() {
  "$RS" dev/compoisk-cost.R > "$O/cost-after-final.txt" 2>&1
  echo "P0A done $(date)"
}
p0b() {
  "$RS" dev/compoisk-acc.R > "$O/acc-after.txt" 2>&1
  "$RS" dev/compoisk-acc2.R > "$O/acc2.txt" 2>&1
  "$RS" dev/compoisk-fit.R > "$O/fit-after-final.txt" 2>&1
  "$RS" dev/compoisk-fit3.R > "$O/fit3-after-final.txt" 2>&1
  "$RS" dev/compoisk-window.R > "$O/window-after-final.txt" 2>&1
  "$RS" dev/compoisk-prof2.R > "$O/prof2-final.txt" 2>&1
  echo "P0B done $(date)"
}
p0a &
p0b &
wait
echo "PHASE0 END $(date)"

jobs=()
for f in tests/testthat/test-*.R; do jobs+=("frmtmb:$f"); done
for d in extensions/*/; do
  p=$(basename "$d")
  for f in "$d"tests/testthat/test-*.R; do
    [ -f "$f" ] && jobs+=("$p:${f#./}")
  done
done
echo "ALL jobs ${#jobs[@]}"
rm -rf "$O/all"
bash dev/compoisk-runfiles.sh "$O/all" "${jobs[@]}"
echo "ALL ran $(wc -l < "$O/all/summary.txt") of ${#jobs[@]} $(date)"

echo "== sessions $(date)"
export FRMTMB_RELLIB="$LIB;C:/Users/adf44/source/r/rellib-r27"
bash dev/release/run-sessions.sh compoisk-suite 2
echo "SESSIONS END $(date)"
unset FRMTMB_RELLIB

ob=(frmtmb:tests/testthat/test-com-poisson.R frmtmb:tests/testthat/test-compois.R
    frmtmb:tests/testthat/test-cdfs.R frmtmb:tests/testthat/test-cens-windows.R
    frmtmb:tests/testthat/test-tmb-examples.R
    frmtmb:tests/testthat/test-simulate-density.R)
for v in 0.3.26 0.3.32; do
  echo "== OpenBLAS $v lapack $(date)"
  if bash dev/ciharden-openblas.sh "$v" lapack > "$O/openblas-build-$v.txt" 2>&1; then
    rm -rf "$O/ob-$v"
    COMPOISK_RS="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe" \
      bash dev/compoisk-runfiles.sh "$O/ob-$v" "${ob[@]}"
  else
    echo "OpenBLAS $v build FAILED"; tail -5 "$O/openblas-build-$v.txt"
  fi
done
rm -rf "$ROOT/dev/ciharden-out"

echo "== check $(date)"
unset FRMTMB_BRMS_FIT_TESTS
CK="$ROOT/dev/compoisk-check"
rm -rf "$CK"; mkdir -p "$CK/frmtmb"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export RSTUDIO_PANDOC="C:\\Program Files\\RStudio\\resources\\app\\bin\\quarto\\bin\\tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
( cd "$CK/frmtmb" && "$R" CMD build "$ROOT" > build.txt 2>&1 &&
  "$R" CMD check --as-cran "$(ls -t ./*.tar.gz | head -1)" > check.txt 2>&1 )
echo "CHECK frmtmb: $(grep -a '^Status:' "$CK/frmtmb/check.txt" 2>/dev/null || echo 'no Status line')"
echo "COMPOISK FINAL DONE $(date)"
