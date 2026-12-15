#!/usr/bin/env bash
# Lane runoff, the long runs, at most two R processes at once:
#  1. every suite (core and the eight extensions), one file per process,
#     plain tier (NOT_CRAN only), on the lane build;
#  2. core's brms-gated files (FRMTMB_BRMS_FIT_TESTS=true);
#  3. each suite in one session, forward order;
#  4. R CMD check --as-cran of core in dev/runoff-check/;
#  5. the equivalence pairs with thres() (p049, p145) on the lane build.
# Log dev/runoff-tests/full.log, last line "RUNOFF FULL DONE".
set -u
WT=/c/Users/adf44/source/r/frmtmb-wt-runoff
cd "$WT" || exit 1
LOG=$WT/dev/runoff-tests/full.log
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

# the evidence assertion added after the first OpenBLAS run
OPENBLAS_NUM_THREADS=4 bash dev/runoff-ob.sh > dev/runoff-tests/ob2.log 2>&1
say "openblas: $(grep -E '^0.3' dev/runoff-tests/ob2.log | sed 's/blas: .*threads=4 gemm600=[0-9.]* //' | tr '\n' ';') $(tail -1 dev/runoff-tests/ob2.log)"
rm -rf dev/ciharden-out
unset OPENBLAS_NUM_THREADS

L=dev/runoff-tests/plain.lst; : > "$L"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$L"; done
for d in extensions/*/; do
  p=$(basename "$d")
  for f in "$d"tests/testthat/test-*.R; do [ -f "$f" ] && echo "$p $f" >> "$L"; done
done
say "plain: $(wc -l < "$L") files"
bash dev/runoff-run-par.sh plain "$L" 2 >> "$LOG" 2>&1
say "plain: $(grep -a '^RESULT' dev/runoff-tests/plain.log | awk '{for(i=3;i<=NF;i++){split($i,a,"=");s[a[1]]+=a[2]}} END{for(k in s) printf "%s=%d ", k, s[k]}')"
say "plain non-zero: $(grep -a '^RESULT' dev/runoff-tests/plain.log | grep -E 'fail=[1-9]|err=[1-9]|warn=[1-9]' | tr '\n' ';')"
say "plain no result: $(grep -ac 'NO RESULT' dev/runoff-tests/plain.log)"

L=dev/runoff-tests/brms.lst; : > "$L"
for f in $(grep -l FRMTMB_BRMS_FIT_TESTS tests/testthat/test-*.R); do echo "frmtmb $f" >> "$L"; done
say "brms: $(wc -l < "$L") files"
FRMTMB_BRMS_FIT_TESTS=true bash dev/runoff-run-par.sh brms "$L" 2 >> "$LOG" 2>&1
say "brms: $(grep -a '^RESULT' dev/runoff-tests/brms.log | awk '{for(i=3;i<=NF;i++){split($i,a,"=");s[a[1]]+=a[2]}} END{for(k in s) printf "%s=%d ", k, s[k]}')"
say "brms non-zero: $(grep -a '^RESULT' dev/runoff-tests/brms.log | grep -E 'fail=[1-9]|err=[1-9]|warn=[1-9]' | tr '\n' ';')"

ORDERS=forward bash dev/runoff-sessions.sh sessions 2 >> "$LOG" 2>&1
say "sessions: $(grep -a '^SESSION' dev/runoff-tests/sessions.log | tr '\n' ';')"
say "sessions LEAK lines $(grep -ac '^LEAK' dev/runoff-tests/sessions.log), untagged $(grep -a '^LEAK' dev/runoff-tests/sessions.log | grep -vc '\[')"

bash dev/runoff-check.sh frmtmb > dev/runoff-tests/check.log 2>&1
say "check: $(grep -E 'Status|NO ' dev/runoff-tests/check.log | tr '\n' ' ')"

export FRMTMB_EQUIV_LIB="C:/Users/adf44/source/r/wt-runoff-lib;C:/Users/adf44/source/r/rellib-r31"
for id in p049 p145; do
  bash dev/fitcorpus/rscript.sh dev/equiv-measure.R $id dev/runoff-equiv-out --force > dev/runoff-equiv-out-$id.log 2>&1
  say "equiv $id rc=$?"
done
say "RUNOFF FULL DONE"
