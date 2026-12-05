#!/usr/bin/env bash
# Lane ordinal, round of 2026-12-03: the long runs, one after another,
# never more than two R processes at once.
#
#   nohup bash dev/ordinal-r87-driver.sh > dev/ordinal-r87-out/driver.txt 2>&1 &
#
# 1. brms-15 and brms-20 under brms 2.23.0 and 2.24.0, and the d238
#    ledger row before and after;
# 2. the gated files that reach the ordinal, categorical and link code
#    (FRMTMB_BRMS_FIT_TESTS=true);
# 3. every test file of core and of the eight extensions, one process
#    per file, the job list built from the test directories now;
# 4. every suite in one session, three ways.
# The last line of dev/ordinal-r87-out/driver.txt is "DRIVER DONE".
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
O=dev/ordinal-r87-out
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$ROOT/dev/stan-cache"
export NOT_CRAN=true
: "${TMP:?TMP is unset}"
stamp() { echo "$(date +%H:%M:%S) $*"; }

stamp "phase 0: the new tests on the base build"
for f in test-ordinal-tails test-softmax-tails; do
  "$RS" dev/ordinal-r87-runtest.R before frmtmb tests/testthat/$f.R \
    > $O/t-$f-before.txt 2>&1 &
done
wait
grep -h '^RESULT' $O/t-test-ordinal-tails-before.txt \
  $O/t-test-softmax-tails-before.txt

stamp "phase 1: brms reruns"
"$RS" dev/ordinal-r87-brms15.R brms223 > $O/brms15-223.txt 2>&1 &
"$RS" dev/ordinal-r87-brms15.R brms224 > $O/brms15-224.txt 2>&1 &
wait
"$RS" dev/ordinal-r87-brms20.R acat_probit brms223 > $O/brms20-223.txt 2>&1 &
"$RS" dev/ordinal-r87-brms20.R acat_probit brms224 > $O/brms20-224.txt 2>&1 &
wait
"$RS" dev/ordinal-r87-d238.R before > $O/d238-before.txt 2>&1 &
"$RS" dev/ordinal-r87-d238.R after > $O/d238-after.txt 2>&1 &
wait
grep -h -E '^BRMS15|^GRAD|^LP case=acat_probit point=opt|^lib:' \
  $O/brms15-*.txt $O/brms20-*.txt
grep -h 'cumulative equivalent' $O/d238-*.txt

stamp "phase 2: gated files"
: > $O/gated.jobs
for f in $(grep -l 'skip_unless_brms_fit\|FRMTMB_BRMS_FIT_TESTS' \
             tests/testthat/test-*.R | xargs grep -l -E \
             'cumulative|sratio|cratio|acat\(|categorical|multinomial|dirichlet|cauchit|probit|cloglog|softit'); do
  echo "frmtmb $f" >> $O/gated.jobs
done
for f in $(grep -l 'skip_unless_brms_fit\|FRMTMB_BRMS_FIT_TESTS' \
             extensions/frmtmb.sample/tests/testthat/test-*.R | xargs grep -l -E \
             'cumulative|sratio|cratio|acat\(|categorical|multinomial|dirichlet|cauchit|probit|cloglog|softit'); do
  echo "frmtmb.sample $f" >> $O/gated.jobs
done
FRMTMB_BRMS_FIT_TESTS=true bash dev/ordinal-r87-par.sh gated $O/gated.jobs 2 after

stamp "phase 3: every file"
: > $O/full.jobs
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> $O/full.jobs; done
for p in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn frmtmb.ode \
         frmtmb.sample frmtmb.spatial frmtmb.survival; do
  for f in extensions/$p/tests/testthat/test-*.R; do
    echo "$p $f" >> $O/full.jobs
  done
done
bash dev/ordinal-r87-par.sh full $O/full.jobs 2 after

stamp "phase 4: sessions"
bash dev/ordinal-r87-sessions.sh r87sess 2

stamp "DRIVER DONE"
