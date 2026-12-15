#!/usr/bin/env bash
# Lane olre's long runs, one after another, two R processes at a time:
#   A. every suite (core and the eight extensions), one file per process;
#   B. every suite in one session, three orders (run-sessions.sh);
#   C. the [JOIN] sample (DEFECT draws 0 to 4, NOREPRO and CONTROL draw
#      0) on the lane's build, from the corpus copy dev/olre-corpus;
#   D. R CMD check --as-cran of core.
# Run from anywhere: bash dev/olre-drive.sh   Last line: OLRE DRIVE DONE
cd /c/Users/adf44/source/r/frmtmb-wt-olre || exit 1
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-olre-lib"
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-olre/dev/stan-cache
mkdir -p dev/olre-out
echo "START $(date +%T)"
# A: the job list from the test directories, now
L=dev/olre-out/jobs.txt
: > "$L"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$L"; done
for d in extensions/*/; do
  p=$(basename "$d")
  for f in "$d"tests/testthat/test-*.R; do
    [ -f "$f" ] && echo "$p ${f}" >> "$L"
  done
done
echo "A jobs $(wc -l < "$L") $(date +%T)"
bash dev/olre-run-par.sh suites "$L" 2 > dev/olre-out/suites-driver.log 2>&1
echo "A $(tail -n 1 dev/olre-out/suites.log) $(date +%T)"
# B
bash dev/olre-run-sessions.sh sessions 2 > dev/olre-out/sessions-driver.log 2>&1
echo "B $(tail -n 1 dev/olre-out/sessions.log) $(date +%T)"
# C
NEW="C:/Users/adf44/source/r/wt-olre-lib;C:/Users/adf44/source/r/rellib-r31"
O=dev/olre-out/join-new
mkdir -p $O/logs
all=$(ls dev/olre-corpus/cases | sed 's/[.]R$//')
def=$(echo "$all" | grep '^d-')
rest=$(echo "$all" | grep -v '^d-')
echo "$def" | FC_MAX_DRAWS=5 xargs -P 2 -I{} bash -c \
  'bash dev/fitcorpus/rscript.sh dev/olre-corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$NEW" "$O"
echo "$rest" | FC_MAX_DRAWS=1 xargs -P 2 -I{} bash -c \
  'bash dev/fitcorpus/rscript.sh dev/olre-corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$NEW" "$O"
bash dev/fitcorpus/rscript.sh dev/olre-corpus/bind.R "$O" > "$O/logs/bind.log" 2>&1
echo "C $(tail -n 1 "$O/logs/bind.log") $(date +%T)"
# D
bash dev/olre-check.sh frmtmb > dev/olre-out/check-driver.log 2>&1
echo "D $(grep -h '^Status:' dev/olre-check/frmtmb/check.log) $(date +%T)"
echo "OLRE DRIVE DONE $(date +%T)"
