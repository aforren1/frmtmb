#!/usr/bin/env bash
# Lane cert, second run after the suite fixes: install, the fixed files
# one per process, the new and changed SE/warning tests under OpenBLAS
# with LAPACK (0.3.26, 0.3.32), R CMD check --as-cran of core and the
# three extensions whose tests changed, and the core session. At most two
# R processes at once. Log dev/cert-out/driver2.log, last line
# "DRIVER2 DONE".
set -u
WT=C:/Users/adf44/source/r/frmtmb-wt-cert
cd "$WT" || exit 1
LOG=$WT/dev/cert-out/driver2.log
LANE="C:/Users/adf44/source/r/wt-cert-lib;C:/Users/adf44/source/r/rellib-r29"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
: > "$LOG"
say "driver2 pid $$"

sh dev/cert-install.sh > dev/cert-out/install2.log 2>&1
say "install: $(tail -1 dev/cert-out/install2.log)"

: > dev/cert-out/jobs-fix.txt
for f in arg-refusal bracket-access cert latres mo-coding review-v29 \
         nl-family se-conv; do
  echo "frmtmb tests/testthat/test-$f.R" >> dev/cert-out/jobs-fix.txt
done
bash dev/cert-runpar.sh fix dev/cert-out/jobs-fix.txt 2 >> "$LOG" 2>&1
cat dev/cert-out/fix.log >> "$LOG"

export OPENBLAS_NUM_THREADS=4
for ver in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh "$ver" lapack > dev/cert-out/ob$ver-build.log 2>&1
  R="dev/ciharden-out/Rob$ver-lapack/bin/x64/Rscript.exe"
  if [ ! -x "$R" ]; then say "OpenBLAS $ver: no R built"; continue; fi
  for f in cert se-conv; do
    NOT_CRAN=true "$R" dev/cert-test1.R tests/testthat/test-$f.R \
      > dev/cert-out/ob$ver-$f.log 2>&1
    say "OpenBLAS $ver lapack: $(grep -a '^BLAS' dev/cert-out/ob$ver-$f.log | cut -c1-80) $(grep -a '^RESULT' dev/cert-out/ob$ver-$f.log)"
  done
done
unset OPENBLAS_NUM_THREADS

bash dev/cert-check.sh frmtmb frmtmb.sample frmtmb.spatial frmtmb.survival \
  > dev/cert-out/check.log 2>&1
say "check: $(grep -E 'Status|NO ' dev/cert-out/check.log | tr '\n' ' ')"

export FRMTMB_RELLIB="$LANE" NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$WT/dev/stan-cache"
"$RS" dev/release/run-session.R frmtmb forward "$WT/tests/testthat" \
  > dev/cert-out/sessions/frmtmb-2.txt 2>&1
say "session: $(grep -a '^SESSION' dev/cert-out/sessions/frmtmb-2.txt | tail -1) leaks $(grep -ac '^LEAK' dev/cert-out/sessions/frmtmb-2.txt) untagged $(grep -a '^LEAK' dev/cert-out/sessions/frmtmb-2.txt | grep -vc 'with load of')"
say "DRIVER2 DONE"
