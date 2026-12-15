#!/usr/bin/env bash
# Review fix: the test files that call fitted() or predict() on an
# ordinal or ordbeta model (core and extensions), plus test-se-limit.R
# and test-cert-flat.R, one file per process, two at a time, on the lane
# build; then the gated brms files among them; then the four changed
# files under OpenBLAS 0.3.26 and 0.3.32 with LAPACK.
# Log dev/runoff-tests/predtests.log, last line "RUNOFF PREDTESTS DONE".
set -u
WT=/c/Users/adf44/source/r/frmtmb-wt-runoff
cd "$WT" || exit 1
LOG=$WT/dev/runoff-tests/predtests.log
mkdir -p dev/runoff-tests
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
: > "$LOG"
say "driver pid $$"
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-runoff-lib
export NOT_CRAN=true
unset FRMTMB_BRMS_FIT_TESTS FRMTMB_DRMTMB_FIT_TESTS FRMTMB_FUZZ \
  FRMTMB_SCALE_TESTS FRMTMB_SAMPLER_GATES OPENBLAS_NUM_THREADS
bash dev/fitcorpus/rscript.sh -e '.libPaths(c("C:/Users/adf44/source/r/wt-runoff-lib","C:/Users/adf44/source/r/rellib-r31","C:/Users/adf44/AppData/Local/R/win-library/4.6")); for (p in c("RTMB","frmtmb","brms")) cat(p, as.character(packageVersion(p)), dirname(find.package(p)), "\n")' >> "$LOG" 2>&1

L=dev/runoff-tests/pred.lst; : > "$L"
for f in tests/testthat/test-*.R extensions/*/tests/testthat/test-*.R; do
  case "$f" in
    */test-se-limit.R|*/test-cert-flat.R) hit=1 ;;
    *) hit=0
       if grep -qE "cumulative\(|acat\(|sratio\(|cratio\(|ordbeta\(|thres\(" "$f" &&
          grep -qE "fitted\(|predict\(|posterior_epred|conditional_effects|marginal" "$f"; then hit=1; fi ;;
  esac
  [ "$hit" = 1 ] || continue
  case "$f" in
    extensions/*) p=$(echo "$f" | cut -d/ -f2) ;;
    *) p=frmtmb ;;
  esac
  echo "$p $f" >> "$L"
done
say "pred: $(wc -l < "$L") files"
bash dev/runoff-run-par.sh pred "$L" 2 >> "$LOG" 2>&1
say "pred: $(grep -a '^RESULT' dev/runoff-tests/pred.log | awk '{for(i=3;i<=NF;i++){split($i,a,"=");s[a[1]]+=a[2]}} END{for(k in s) printf "%s=%d ", k, s[k]}')"
say "pred non-zero: $(grep -a '^RESULT' dev/runoff-tests/pred.log | grep -E 'fail=[1-9]|err=[1-9]|warn=[1-9]' | tr '\n' ';')"
say "pred no result: $(grep -ac 'NO RESULT' dev/runoff-tests/pred.log)"

L2=dev/runoff-tests/predbrms.lst; : > "$L2"
while read -r p f; do
  grep -q FRMTMB_BRMS_FIT_TESTS "$f" && echo "$p $f" >> "$L2"
done < "$L"
say "predbrms: $(wc -l < "$L2") files"
if [ -s "$L2" ]; then
  FRMTMB_BRMS_FIT_TESTS=true bash dev/runoff-run-par.sh predbrms "$L2" 2 >> "$LOG" 2>&1
  say "predbrms: $(grep -a '^RESULT' dev/runoff-tests/predbrms.log | awk '{for(i=3;i<=NF;i++){split($i,a,"=");s[a[1]]+=a[2]}} END{for(k in s) printf "%s=%d ", k, s[k]}')"
  say "predbrms non-zero: $(grep -a '^RESULT' dev/runoff-tests/predbrms.log | grep -E 'fail=[1-9]|err=[1-9]|warn=[1-9]' | tr '\n' ';')"
fi

export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export OPENBLAS_NUM_THREADS=4 ROUND_BASE=C:/Users/adf44/source/r/rellib-r31
for ver in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh "$ver" lapack > dev/runoff-tests/obbuild$ver.log 2>&1
  R="dev/ciharden-out/Rob$ver-lapack/bin/x64/Rscript.exe"
  [ -x "$R" ] || { say "no $R"; continue; }
  for f in test-ordinal-disc-thres.R test-ordbeta.R test-se-limit.R test-cert-flat.R; do
    lg="dev/runoff-tests/obr$ver-${f%.R}.log"
    "$R" dev/runoff-ob1.R "C:/Users/adf44/source/r/wt-runoff-lib" frmtmb "tests/testthat/$f" > "$lg" 2>&1
    say "ob $ver $(grep -E '^RTMB|^blas|^RESULT' "$lg" | sed 's/blas: .*threads=4 gemm600=/gemm600=/' | tr '\n' ' ')"
  done
done
rm -rf dev/ciharden-out
say "ciharden-out removed: $([ -d dev/ciharden-out ] && echo no || echo yes)"
say "RUNOFF PREDTESTS DONE"
