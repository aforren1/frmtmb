#!/usr/bin/env bash
# Re-review R4, on the final build, at most two R processes at once:
#  1. the four changed test files under OpenBLAS 0.3.26 and 0.3.32;
#  2. every suite (core and the eight extensions), one file per
#     process, plain tier;
#  3. core's brms-gated files;
#  4. each suite in one session, forward order;
#  5. R CMD check --as-cran of core;
#  6. the acceptance fixtures, scored against rellib-r31.
# Log dev/runoff-tests/r4.log, last line "RUNOFF R4 DONE".
set -u
WT=/c/Users/adf44/source/r/frmtmb-wt-runoff
cd "$WT" || exit 1
LOG=$WT/dev/runoff-tests/r4.log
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

(
  export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
  export OPENBLAS_NUM_THREADS=4 ROUND_BASE=C:/Users/adf44/source/r/rellib-r31
  for ver in 0.3.26 0.3.32; do
    bash dev/ciharden-openblas.sh "$ver" lapack > dev/runoff-tests/r4obbuild$ver.log 2>&1
    R="dev/ciharden-out/Rob$ver-lapack/bin/x64/Rscript.exe"
    [ -x "$R" ] || { say "no $R"; continue; }
    for f in test-ordinal-disc-thres.R test-ordbeta.R test-se-limit.R test-cert-flat.R; do
      lg="dev/runoff-tests/r4ob$ver-${f%.R}.log"
      "$R" dev/runoff-ob1.R "C:/Users/adf44/source/r/wt-runoff-lib" frmtmb "tests/testthat/$f" > "$lg" 2>&1
      say "ob $ver $(grep -E '^blas|^RESULT' "$lg" | sed 's/blas: .*threads=4 gemm600=/gemm600=/' | tr '\n' ' ')"
    done
  done
  rm -rf dev/ciharden-out
  say "ciharden-out removed: $([ -d dev/ciharden-out ] && echo no || echo yes)"
)

L=dev/runoff-tests/r4plain.lst; : > "$L"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$L"; done
for d in extensions/*/; do
  p=$(basename "$d")
  for f in "$d"tests/testthat/test-*.R; do [ -f "$f" ] && echo "$p $f" >> "$L"; done
done
say "plain: $(wc -l < "$L") files"
bash dev/runoff-run-par.sh r4plain "$L" 2 >> "$LOG" 2>&1
say "plain: $(grep -a '^RESULT' dev/runoff-tests/r4plain.log | awk '{for(i=3;i<=NF;i++){split($i,a,"=");s[a[1]]+=a[2]}} END{for(k in s) printf "%s=%d ", k, s[k]}')"
say "plain non-zero: $(grep -a '^RESULT' dev/runoff-tests/r4plain.log | grep -E 'fail=[1-9]|err=[1-9]|warn=[1-9]' | tr '\n' ';')"
say "plain no result: $(grep -ac 'NO RESULT' dev/runoff-tests/r4plain.log)"

L=dev/runoff-tests/r4brms.lst; : > "$L"
for f in $(grep -l FRMTMB_BRMS_FIT_TESTS tests/testthat/test-*.R); do echo "frmtmb $f" >> "$L"; done
say "brms: $(wc -l < "$L") files"
FRMTMB_BRMS_FIT_TESTS=true bash dev/runoff-run-par.sh r4brms "$L" 2 >> "$LOG" 2>&1
say "brms: $(grep -a '^RESULT' dev/runoff-tests/r4brms.log | awk '{for(i=3;i<=NF;i++){split($i,a,"=");s[a[1]]+=a[2]}} END{for(k in s) printf "%s=%d ", k, s[k]}')"
say "brms non-zero: $(grep -a '^RESULT' dev/runoff-tests/r4brms.log | grep -E 'fail=[1-9]|err=[1-9]|warn=[1-9]' | tr '\n' ';')"

ORDERS=forward bash dev/runoff-sessions.sh r4sessions 2 >> "$LOG" 2>&1
say "sessions: $(grep -a '^SESSION' dev/runoff-tests/r4sessions.log | tr '\n' ';')"
say "sessions LEAK lines $(grep -ac '^LEAK' dev/runoff-tests/r4sessions.log), untagged $(grep -a '^LEAK' dev/runoff-tests/r4sessions.log | grep -vc '\[')"

bash dev/runoff-check.sh frmtmb > dev/runoff-tests/r4check.log 2>&1
say "check: $(grep -E 'Status|NO ' dev/runoff-tests/r4check.log | tr '\n' ' ')"

bash dev/fitcorpus/rscript.sh dev/runoff-accept.R after dev/runoff-accept-after3.tsv > dev/runoff-accept-after3.log 2>&1
bash dev/fitcorpus/rscript.sh dev/runoff-score.R dev/runoff-accept-before.tsv dev/runoff-accept-after3.tsv > dev/runoff-score3.log 2>&1
say "accept: $(tail -1 dev/runoff-accept-after3.log); score rows $(head -1 dev/runoff-score3.log)"
say "RUNOFF R4 DONE"
