#!/usr/bin/env bash
# Lane cox: the long jobs, one after another, at most two R processes at
# once. Start detached:
#   nohup bash dev/cox-driver.sh > dev/cox-out/driver.log 2>&1 &
# Per-job output goes to dev/cox-out/drv/; the last line of the driver
# log is "COX DRIVER DONE".
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-cox
cd "$ROOT"
OUT="$ROOT/dev/cox-out/drv"
rm -rf "$OUT"; mkdir -p "$OUT"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
: "${TMP:?TMP is unset}"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
N=2
wait_slot() { while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 2; done; }
echo "start $(date)"

# --- A. one test file per process --------------------------------------
list="$OUT/jobs.txt"; : > "$list"
for f in extensions/frmtmb.survival/tests/testthat/test-*.R; do
  echo "after frmtmb.survival $f" >> "$list"
done
for f in $(grep -l "frmtmb.survival\|cox()" tests/testthat/test-*.R); do
  echo "after frmtmb $f" >> "$list"
done
for f in $(grep -l "frmtmb.survival\|cox()" \
           extensions/frmtmb.sample/tests/testthat/test-*.R); do
  echo "after frmtmb.sample $f" >> "$list"
done
echo "b223 frmtmb.survival extensions/frmtmb.survival/tests/testthat/test-cox-bhaz.R" >> "$list"
echo "before frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-cox-draws.R" >> "$list"
echo "jobs: $(wc -l < "$list")"
while read -r arm p f; do
  wait_slot
  o="$OUT/A-$arm-$p--$(basename "$f" .R).txt"
  ( "$RS" dev/cox-run-test.R "$arm" "$p" "$f" > "$o" 2>&1 ) &
done < "$list"
wait
for o in "$OUT"/A-*.txt; do
  hit=$(grep -a "^RESULT" "$o" | tail -1)
  echo "$(basename "$o" .txt): ${hit:-NO RESULT LINE}"
done
echo "A done $(date)"

# --- B. whole suites in one session, three orders ----------------------
for p in frmtmb.survival frmtmb.sample; do
  d="$ROOT/extensions/$p/tests/testthat"
  for o in forward reverse preload; do
    wait_slot
    ( "$RS" dev/cox-run-session.R "$p" "$o" "$d" > "$OUT/B-$p--$o.txt" 2>&1 ) &
  done
done
wait
for o in "$OUT"/B-*.txt; do
  hit=$(grep -a "^SESSION" "$o" | tail -1)
  echo "$(basename "$o" .txt): ${hit:-NO SESSION LINE}"
  grep -a -E "^DETAIL (FAIL|ERROR|WARN) |^LEAK " "$o" | head -20
done
echo "B done $(date)"

# --- C. OpenBLAS 0.3.26 with LAPACK ------------------------------------
if bash dev/ciharden-openblas.sh 0.3.26 lapack > "$OUT/C-build.txt" 2>&1; then
  ORS="$ROOT/dev/ciharden-out/Rob0.3.26-lapack/bin/Rscript.exe"
  export OPENBLAS_NUM_THREADS=4
  for j in "frmtmb.survival test-cox-bhaz" "frmtmb.survival test-cox" \
           "frmtmb.survival test-cox-bounds" "frmtmb.sample test-cox-draws"; do
    set -- $j
    wait_slot
    ( "$ORS" dev/cox-run-test.R after "$1" \
        "extensions/$1/tests/testthat/$2.R" > "$OUT/C-$1--$2.txt" 2>&1 ) &
  done
  wait
  unset OPENBLAS_NUM_THREADS
  tail -3 "$OUT/C-build.txt"
  for o in "$OUT"/C-frmtmb*.txt; do
    hit=$(grep -a "^RESULT" "$o" | tail -1)
    echo "$(basename "$o" .txt): ${hit:-NO RESULT LINE}"
  done
else
  echo "C: OpenBLAS build failed"; tail -5 "$OUT/C-build.txt"
fi
echo "C done $(date)"

# --- D. R CMD check --as-cran, one package at a time -------------------
CK="$ROOT/dev/cox-check"
rm -rf "$CK"; mkdir -p "$CK"
export R_LIBS="C:/Users/adf44/source/r/wt-cox-lib;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
for p in frmtmb.survival frmtmb.sample; do
  ( cd "$CK" && "$R" CMD build "$ROOT/extensions/$p" > "$OUT/D-$p-build.txt" 2>&1
    tgz=$(ls -t "$CK"/"$p"_*.tar.gz 2>/dev/null | head -1)
    if [ -n "$tgz" ]; then
      "$R" CMD check --as-cran "$tgz" > "$OUT/D-$p-check.txt" 2>&1
    else
      echo "NO TARBALL" > "$OUT/D-$p-check.txt"
    fi )
  echo "$p: $(grep -a "^Status" "$OUT/D-$p-check.txt" | tail -1)"
done
echo "D done $(date)"
echo "COX DRIVER DONE"
