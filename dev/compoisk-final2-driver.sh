#!/usr/bin/env bash
# Lane compoisk, after the final driver: the mean form at a mode below
# exp(-745) (the term formula fix in cmp_lw()) and the cost text. Install,
# the mean-form check (dbg5), the accuracy table on the lane build, the
# files that read a COM-Poisson family, the family list or the cache
# list, one R process each, gated, two at a time; the COM-Poisson files
# under OpenBLAS 0.3.26 and 0.3.32 with LAPACK; R CMD check --as-cran of
# frmtmb again (the code changed after the first).
#
#   nohup bash dev/compoisk-final2-driver.sh > dev/compoisk-out/final2-driver.txt 2>&1 &
#
# The last line is "COMPOISK FINAL2 DONE".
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
bash dev/compoisk-install.sh > "$O/install-final2.txt" 2>&1
echo "INSTALL: $(tail -n 1 "$O/install-final2.txt")"
"$RS" dev/compoisk-dbg5.R > "$O/dbg5-final2.txt" 2>&1
"$RS" dev/compoisk-acc.R > "$O/acc-after-final2.txt" 2>&1
cp "$O/acc-after.rds" "$O/acc-after-final2.rds"
"$RS" dev/compoisk-acc2.R > "$O/acc2-final2.txt" 2>&1
echo "ACC done $(date)"

jobs=()
for f in test-com-poisson test-compois test-cdfs test-cens-windows \
         test-tmb-examples test-simulate-density test-families \
         test-nl-family test-brms-families test-hurdle-nb-zoib \
         test-compat test-latres-brms test-registry-helper; do
  jobs+=("frmtmb:tests/testthat/$f.R")
done
jobs+=("frmtmb.sample:extensions/frmtmb.sample/tests/testthat/test-default-priors-dpar.R")
jobs+=("frmtmb.eam:extensions/frmtmb.eam/tests/testthat/test-family.R")
rm -rf "$O/reach2"
bash dev/compoisk-runfiles.sh "$O/reach2" "${jobs[@]}"
echo "REACH ran $(wc -l < "$O/reach2/summary.txt") of ${#jobs[@]} $(date)"

ob=(frmtmb:tests/testthat/test-com-poisson.R frmtmb:tests/testthat/test-compois.R
    frmtmb:tests/testthat/test-cdfs.R frmtmb:tests/testthat/test-cens-windows.R
    frmtmb:tests/testthat/test-tmb-examples.R
    frmtmb:tests/testthat/test-simulate-density.R)
for v in 0.3.26 0.3.32; do
  echo "== OpenBLAS $v lapack $(date)"
  if bash dev/ciharden-openblas.sh "$v" lapack > "$O/openblas2-build-$v.txt" 2>&1; then
    rm -rf "$O/ob2-$v"
    COMPOISK_RS="$ROOT/dev/ciharden-out/Rob$v-lapack/bin/Rscript.exe" \
      bash dev/compoisk-runfiles.sh "$O/ob2-$v" "${ob[@]}"
  else
    echo "OpenBLAS $v build FAILED"; tail -n 5 "$O/openblas2-build-$v.txt"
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
( cd "$CK/frmtmb" && "$R" CMD build "$ROOT" > build.txt 2>&1 &&
  "$R" CMD check --as-cran "$(ls -t ./*.tar.gz | head -1)" > check.txt 2>&1 )
echo "CHECK frmtmb: $(grep -a '^Status:' "$CK/frmtmb/check.txt" 2>/dev/null || echo 'no Status line')"
echo "COMPOISK FINAL2 DONE $(date)"
