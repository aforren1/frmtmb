#!/usr/bin/env bash
# Lane nlpole: the nonlinear test files (dev/nlpole-nl.jobs) on both arms,
# one process at a time, the arms interleaved file by file so that both
# see the same load; NOT_CRAN and FRMTMB_BRMS_FIT_TESTS on (the brms fit
# tests of test-nl-brms.R and test-nl-stan-funs.R run). Prints, per file
# and arm, the wall seconds of the process and its RESULT line.
#   bash dev/nlpole-nltime.sh > dev/nlpole-out/nltime.txt
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-nlpole/dev/stan-cache
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
mkdir -p dev/nlpole-out/nltime
while read -r p f; do
  [ -n "$p" ] || continue
  for arm in before after; do
    if [ $arm = after ]; then
      export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-nlpole-lib
    else
      unset FRMTMB_RELLIB
    fi
    o="dev/nlpole-out/nltime/$arm--$(basename "$f" .R).txt"
    t0=$(date +%s.%N)
    "$RS" dev/release/run-tests.R "$p" "$f" > "$o" 2>&1
    t1=$(date +%s.%N)
    echo "TIME $arm $(basename "$f") secs $(awk -v a="$t0" -v b="$t1" 'BEGIN { printf "%.2f", b - a }') |" \
      "$(grep -a '^lib:' "$o" | head -1 | cut -c1-90) |" \
      "$(grep -a '^RESULT' "$o" | tail -1)"
  done
done < dev/nlpole-nl.jobs
echo "NLTIME DONE"
