#!/usr/bin/env bash
# Lane misc, second pass after mixture(refcat = NA): every test file of
# core and the eight extensions that names mixture(), mixture_probs() or
# refcat, plus the lane's own test files, gated, one R process per file,
# two at a time, on the lane build; then R CMD check --as-cran on core.
# The job list is built from the test directories now.
#   nohup bash dev/misc-driver2.sh > dev/misc-out/driver2.log 2>&1 &
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
export TMP="${TMP:-${TEMP:-}}"
O="$ROOT/dev/misc-out"
echo "driver2 start $(date)"
J="$O/mix.jobs"
: > "$J"
add() {
  for f in $2; do
    if grep -lqE "mixture\(|mixture_probs|refcat" "$f" ||
       echo "$f" | grep -qE "test-(pooled-anova|mrf-newdata|grcov-negchol|mixture-refcat-na)\.R$"; then
      echo "$1 $f" >> "$J"
    fi
  done
}
add frmtmb "tests/testthat/test-*.R"
for p in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn frmtmb.ode \
         frmtmb.sample frmtmb.spatial frmtmb.survival; do
  add "$p" "extensions/$p/tests/testthat/test-*.R"
done
echo "jobs: $(wc -l < "$J")"
export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
unset MISC_LIBS
bash dev/misc-run-par.sh mixgated "$J" 2
echo "mix tier done $(date)"
unset FRMTMB_BRMS_FIT_TESTS
bash dev/misc-check.sh frmtmb
echo "check done $(date)"
echo "MISC DRIVER2 DONE"
