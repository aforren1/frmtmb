#!/usr/bin/env bash
# Lane sedrop: run a list of test files, one R process per file, two at a
# time, through dev/sedrop-test1.R.
#   bash dev/sedrop-files.sh <arm before|after> <job list> <out dir>
# The job list has one "<package> <test file>" line per file. Each file's
# output goes to <out dir>/<package>--<file>.txt; the RESULT lines are
# gathered in list order into <out dir>/results.log, last line
# "FILES DONE ran X of Y".
set -u
arm="$1"; list="$2"; out="$3"
cd /c/Users/adf44/source/r/frmtmb-wt-sedrop || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-sedrop/dev/stan-cache
export NOT_CRAN=true
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
mkdir -p "$out"
rm -f "$out/results.log"
i=0
while read -r p f; do
  [ -n "$p" ] || continue
  i=$((i + 1))
  export R_PARALLEL_PORT=$((11500 + i % 2))
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 1; done
  o="$out/$p--$(basename "$f" .R).txt"
  ( "$RS" dev/sedrop-test1.R "$arm" "$p" "$f" > "$o" 2>&1 ) &
done < "$list"
wait
want=0; ran=0
while read -r p f; do
  [ -n "$p" ] || continue
  want=$((want + 1))
  o="$out/$p--$(basename "$f" .R).txt"
  hit=$(grep -a "^RESULT" "$o" | tail -1)
  if [ -n "$hit" ]; then
    ran=$((ran + 1)); echo "$p $hit" >> "$out/results.log"
  else
    echo "$p NO RESULT LINE for $f" >> "$out/results.log"
  fi
done < "$list"
echo "FILES DONE ran $ran of $want" >> "$out/results.log"
echo "FILES DONE ran $ran of $want"
