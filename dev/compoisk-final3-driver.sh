#!/usr/bin/env bash
# Lane compoisk, fix round: everything on the final build, after the
# cost table.
# Install; the accuracy table; one broad row's time and memory; the
# review's scripts on the lane arm; the 15 files that read a COM-Poisson
# family, the family list or the cache list on the reference BLAS and on
# OpenBLAS 0.3.26 and 0.3.32 with LAPACK; every test file of core and
# the extensions, one per process, gated; the sessions; R CMD check
# --as-cran of frmtmb. At most two R processes at once. Start it after
# the interleaved cost driver (dev/compoisk-cost-driver.sh) and after the
# cost text it measures is in the Rd.
#
#   nohup bash dev/compoisk-final3-driver.sh > dev/compoisk-out/final3-driver.txt 2>&1 &
#
# The last line is "COMPOISK FINAL3 DONE".
set -u
ROOT=C:/Users/adf44/source/r/frmtmb-wt-compoisk
cd "$ROOT"
O="$ROOT/dev/compoisk-out"
LIB=C:/Users/adf44/source/r/wt-compoisk-lib
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true COMPOISK_ARM=after
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
echo "START $(date)"
bash dev/compoisk-install.sh > "$O/install-final3.txt" 2>&1
echo "INSTALL: $(tail -n 1 "$O/install-final3.txt")"

RV="$O/rvfix"
rm -rf "$RV"; mkdir -p "$RV"
qa() {
  "$RS" dev/compoisk-acc.R > "$O/acc-after-final3.txt" 2>&1
  cp "$O/acc-after.rds" "$O/acc-after-final3.rds"
  "$RS" dev/compoisk-acc2.R > "$O/acc2-final3.txt" 2>&1
  "$RS" dev/compoisk-mem.R > "$O/mem-final3.txt" 2>&1
  for s in 1 1b 3 5 7 7c 9; do
    RV_ARM=after "$RS" dev/reviews/compoisk-rv-$s.R > "$RV/rv$s.txt" 2>&1
    echo "rv$s exit $?" >> "$RV/exit.txt"
  done
  echo "QA done $(date)"
}
qb() {
  RV_ARM=after "$RS" dev/reviews/compoisk-rv-2.R > "$RV/rv2.txt" 2>&1
  echo "rv2 exit $?" >> "$RV/exit.txt"
  RV_ARM=after "$RS" dev/reviews/compoisk-rv-6.R > "$RV/rv6.txt" 2>&1
  echo "rv6 exit $?" >> "$RV/exit.txt"
  "$RS" dev/reviews/compoisk-rv-4.R > "$RV/rv4.txt" 2>&1
  echo "rv4 exit $?" >> "$RV/exit.txt"
  "$RS" dev/reviews/compoisk-rv-8.R > "$RV/rv8.txt" 2>&1
  echo "rv8 exit $?" >> "$RV/exit.txt"
  echo "QB done $(date)"
}
qa &
qb &
wait
echo "PHASE A END $(date)"

reach=()
for f in test-com-poisson test-compois test-cdfs test-cens-windows \
         test-tmb-examples test-simulate-density test-families \
         test-nl-family test-brms-families test-hurdle-nb-zoib \
         test-compat test-latres-brms test-registry-helper; do
  reach+=("frmtmb:tests/testthat/$f.R")
done
reach+=("frmtmb.sample:extensions/frmtmb.sample/tests/testthat/test-default-priors-dpar.R")
reach+=("frmtmb.eam:extensions/frmtmb.eam/tests/testthat/test-family.R")
for v in 0.3.26 0.3.32; do
  echo "== OpenBLAS $v lapack $(date)"
  if bash dev/ciharden-openblas.sh "$v" lapack > "$O/openblas3-build-$v.txt" 2>&1; then
    rm -rf "$O/ob3-$v"
    COMPOISK_RS="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe" \
      bash dev/compoisk-runfiles.sh "$O/ob3-$v" "${reach[@]}"
  else
    echo "OpenBLAS $v build FAILED"; tail -n 5 "$O/openblas3-build-$v.txt"
  fi
done
rm -rf "$ROOT/dev/ciharden-out"

jobs=()
for f in tests/testthat/test-*.R; do jobs+=("frmtmb:$f"); done
for d in extensions/*/; do
  p=$(basename "$d")
  for f in "$d"tests/testthat/test-*.R; do
    [ -f "$f" ] && jobs+=("$p:${f#./}")
  done
done
echo "ALL jobs ${#jobs[@]}"
rm -rf "$O/all3"
bash dev/compoisk-runfiles.sh "$O/all3" "${jobs[@]}"
echo "ALL ran $(wc -l < "$O/all3/summary.txt") of ${#jobs[@]} $(date)"

echo "== sessions $(date)"
export FRMTMB_RELLIB="$LIB;C:/Users/adf44/source/r/rellib-r27"
bash dev/release/run-sessions.sh compoisk-suite3 2
echo "SESSIONS END $(date)"
unset FRMTMB_RELLIB

echo "== check $(date)"
unset FRMTMB_BRMS_FIT_TESTS
CK="$ROOT/dev/compoisk-check"
rm -rf "$CK"; mkdir -p "$CK/frmtmb"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export RSTUDIO_PANDOC="C:\\Program Files\\RStudio\\resources\\app\\bin\\quarto\\bin\\tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
( cd "$CK/frmtmb" && "$R" CMD build "$ROOT" > build.txt 2>&1 &&
  "$R" CMD check --as-cran "$(ls -t ./*.tar.gz | head -1)" > check.txt 2>&1 )
echo "CHECK frmtmb: $(grep -a '^Status:' "$CK/frmtmb/check.txt" 2>/dev/null || echo 'no Status line')"
echo "COMPOISK FINAL3 DONE $(date)"
