#!/usr/bin/env bash
# Lane misc, fix round 1: the final pass on the final code, as one
# detached driver (a copy of misc-driver.sh that also checks
# frmtmb.latent):
#   1. every test file of core and the eight extensions, one R process
#      per file, two at a time, gated (NOT_CRAN, FRMTMB_BRMS_FIT_TESTS),
#      on the lane build (wt-misc-lib, uplib-r87, rellib-r25);
#   2. each file with a failure, an error or no RESULT line again on the
#      base build (uplib-r87, rellib-r25), the "before" arm;
#   3. every suite in one session, three orders, two at a time, ungated;
#   4. R CMD check --as-cran on core.
# The job list is built from the test directories now, never stored.
#   nohup bash dev/misc-driver3.sh > dev/misc-out/driver3.log 2>#   nohup bash dev/misc-driver.sh > dev/misc-out/driver.log 2>&1 &1 &
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
export TMP="${TMP:-${TEMP:-}}"
O="$ROOT/dev/misc-out"
mkdir -p "$O"
echo "driver start $(date)"
J="$O/all3.jobs"
: > "$J"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$J"; done
for p in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn frmtmb.ode \
         frmtmb.sample frmtmb.spatial frmtmb.survival; do
  for f in extensions/$p/tests/testthat/test-*.R; do echo "$p $f" >> "$J"; done
done
echo "jobs: $(wc -l < "$J")"

export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
unset MISC_LIBS
bash dev/misc-run-par.sh lane3gated "$J" 2
echo "lane tier done $(date)"

B="$O/base3.jobs"
: > "$B"
while read -r p f; do
  o="$O/lane3gated-files/$p--$(basename "$f" .R).txt"
  r=$(grep -a "^RESULT" "$o" | tail -1)
  if [ -z "$r" ] || echo "$r" | grep -q "LOADERROR" ||
     ! echo "$r" | grep -q " fail=0 err=0 "; then
    echo "$p $f" >> "$B"
  fi
done < "$J"
echo "base jobs: $(wc -l < "$B")"
if [ -s "$B" ]; then
  export MISC_LIBS="C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/source/r/rellib-r25"
  bash dev/misc-run-par.sh base3gated "$B" 2
  unset MISC_LIBS
fi
echo "base tier done $(date)"

unset FRMTMB_BRMS_FIT_TESTS
bash dev/misc-run-sessions.sh sessions3 2
echo "sessions done $(date)"

bash dev/misc-check.sh frmtmb frmtmb.latent
echo "check done $(date)"
echo "MISC DRIVER3 DONE"
