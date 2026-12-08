#!/usr/bin/env bash
# Lane seremeas: the whole validation, one stage after another, at most
# two R processes at a time.
#   1. every test file of core and of the eight extensions, one R process
#      per file, on the lane's build (core files traced: se_axis_remeasure())
#   2. every suite in one session, three orders (dev/release/run-sessions.sh)
#   3. the SE test files under OpenBLAS 0.3.26 and 0.3.32 with LAPACK
#   5. (default with 4) the latent-residual and SE test files after the fix
#   4. R CMD check --as-cran of core
# Usage: nohup bash dev/seremeas-validate6.sh [stages] > dev/seremeas-validate.log 2>&1 &
# stages: any of 1 2 3 4 (default all). The last line is "SEREMEAS DONE".
set -u
WT=/c/Users/adf44/source/r/frmtmb-wt-seremeas
cd "$WT"
STAGES="${*:-5 4}"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$WT/dev/stan-cache
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-seremeas-lib;C:/Users/adf44/source/r/rellib-r27"
: "${TMP:?TMP is unset}"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
N=2
stamp() { date '+%Y-%m-%d %H:%M:%S'; }

run_files() {
  # $1 out dir, $2 Rscript, $3 trace dir or "", then the job list file
  local out="$1" rs="$2" tr="$3" list="$4" port=11900
  rm -rf "$out"; mkdir -p "$out"
  while read -r p f; do
    [ -n "$p" ] || continue
    while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 2; done
    port=$((port + 1))
    o="$out/$p--$(basename "$f" .R).txt"
    ( R_PARALLEL_PORT=$port SEREMEAS_TRACE="$tr" \
        "$rs" "$WT/dev/seremeas-run-tests.R" "$p" "$f" > "$o" 2>&1 ) &
  done < "$list"
  wait
  local want=0 ran=0
  while read -r p f; do
    [ -n "$p" ] || continue
    want=$((want + 1))
    o="$out/$p--$(basename "$f" .R).txt"
    hit=$(grep -a "^RESULT" "$o" | tail -1)
    if [ -n "$hit" ]; then ran=$((ran + 1)); echo "$p $hit"
    else echo "$p NO RESULT LINE for $f"; tail -3 "$o"; fi
  done < "$list"
  echo "FILES ran $ran of $want"
}

if [[ " $STAGES " == *" 1 "* ]]; then
  echo "STAGE 1 start $(stamp)"
  L=$WT/dev/seremeas-jobs.txt
  : > "$L"
  for f in "$WT"/tests/testthat/test-*.R; do echo "frmtmb $f" >> "$L"; done
  for e in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn frmtmb.ode \
           frmtmb.sample frmtmb.spatial frmtmb.survival; do
    for f in "$WT"/extensions/$e/tests/testthat/test-*.R; do
      echo "$e $f" >> "$L"
    done
  done
  echo "jobs: $(wc -l < "$L")"
  TRD=$WT/dev/seremeas-trace6-out
  rm -rf "$TRD"; mkdir -p "$TRD"
  run_files "$WT/dev/seremeas-suite11-files" "$RS" "$TRD" "$L" \
    > "$WT/dev/seremeas-suite11.log" 2>&1
  tail -1 "$WT/dev/seremeas-suite11.log"
  echo "STAGE 1 end $(stamp)"
fi

if [[ " $STAGES " == *" 2 "* ]]; then
  echo "STAGE 2 start $(stamp)"
  bash "$WT/dev/release/run-sessions.sh" seremeas-sess6 "$N" \
    > "$WT/dev/seremeas-sess6-driver.log" 2>&1
  tail -1 "$WT/dev/release/seremeas-sess6.log"
  echo "STAGE 2 end $(stamp)"
fi

if [[ " $STAGES " == *" 3 "* ]]; then
  echo "STAGE 3 start $(stamp)"
  L=$WT/dev/seremeas-jobs-ob.txt
  : > "$L"
  for t in test-se-axis test-se-limit test-se-reparam-reml test-se-reparam \
           test-se-tier test-se-check test-se-lost-re-predict test-se-conv; do
    echo "frmtmb $WT/tests/testthat/$t.R" >> "$L"
  done
  for v in 0.3.26 0.3.32; do
    bash "$WT/dev/ciharden-openblas.sh" "$v" lapack \
      > "$WT/dev/seremeas-ob6-build-$v.log" 2>&1
    tail -2 "$WT/dev/seremeas-ob6-build-$v.log"
    RO="$WT/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
    run_files "$WT/dev/seremeas-ob6-$v-files" "$RO" "" "$L" \
      > "$WT/dev/seremeas-ob6-$v.log" 2>&1
    tail -1 "$WT/dev/seremeas-ob6-$v.log"
  done
  echo "STAGE 3 end $(stamp)"
fi

if [[ " $STAGES " == *" 5 "* ]]; then
  # after the latent-limit fix (se_report(), latres_shift_tk()): every test
  # file that fits a latent residual, and the SE files
  echo "STAGE 5 start $(stamp)"
  L=$WT/dev/seremeas-jobs-10.txt
  : > "$L"
  for f in $(grep -l "cov = TRUE\|latres\|latent residual" \
               "$WT"/tests/testthat/test-*.R) "$WT"/tests/testthat/test-se-*.R; do
    echo "frmtmb $f" >> "$L"
  done
  for e in frmtmb.eam frmtmb.learn frmtmb.sample; do
    for f in $(grep -l "cov = TRUE\|latres\|latent residual" \
                 "$WT"/extensions/$e/tests/testthat/test-*.R); do
      echo "$e $f" >> "$L"
    done
  done
  sort -u -o "$L" "$L"
  echo "jobs: $(wc -l < "$L")"
  run_files "$WT/dev/seremeas-suite10-files" "$RS" "" "$L" \
    > "$WT/dev/seremeas-suite10.log" 2>&1
  tail -1 "$WT/dev/seremeas-suite10.log"
  echo "STAGE 5 end $(stamp)"
fi

if [[ " $STAGES " == *" 4 "* ]]; then
  echo "STAGE 4 start $(stamp)"
  C=$WT/dev/seremeas-check
  rm -rf "$C"; mkdir -p "$C"
  export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
  export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
  export R_LIBS="C:/Users/adf44/source/r/wt-seremeas-lib;C:/Users/adf44/source/r/rellib-r27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
  export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
  R="/c/Program Files/R/R-4.6.1/bin/R.exe"
  ( cd "$C" && "$R" CMD build "$WT" > build.log 2>&1 )
  TB=$(ls "$C"/frmtmb_*.tar.gz | head -1)
  ( cd "$C" && "$R" CMD check --as-cran "$TB" > check.log 2>&1 )
  grep -a "^Status" "$C/check.log"
  echo "STAGE 4 end $(stamp)"
fi
echo "SEREMEAS DONE $(stamp)"
