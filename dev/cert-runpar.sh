#!/usr/bin/env bash
# Run test files one R process per file, N at a time, on the lane build
# (dev/release/run-tests.R with FRMTMB_RELLIB set), and collect each
# file's RESULT line.
#
#   bash dev/cert-runpar.sh <tag> <job list> [N] [libs]
#
# The job list has one "<package> <test file>" line per file. Output:
# dev/cert-out/<tag>-files/<package>--<file>.txt and dev/cert-out/<tag>.log.
# libs: FRMTMB_RELLIB, default the lane library then rellib-r29.
set -u
tag="$1"; list="$2"; N="${3:-2}"
WT=C:/Users/adf44/source/r/frmtmb-wt-cert
export FRMTMB_RELLIB="${4:-C:/Users/adf44/source/r/wt-cert-lib;C:/Users/adf44/source/r/rellib-r29}"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
RUN="$WT/dev/release/run-tests.R"
OUT="$WT/dev/cert-out/$tag-files"
LOG="$WT/dev/cert-out/$tag.log"
RT=/c/rtools45
export PATH="$PATH:$RT/usr/bin:$RT/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE="$WT/dev/stan-cache"
export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
rm -rf "$OUT"; mkdir -p "$OUT"; rm -f "$LOG"
port=11500
while read -r p f; do
  [ -n "$p" ] || continue
  while [ "$(jobs -rp | wc -l)" -ge "$N" ]; do sleep 2; done
  port=$((port + 1))
  o="$OUT/$p--$(basename "$f" .R).txt"
  ( R_PARALLEL_PORT=$port "$RS" "$RUN" "$p" "$f" > "$o" 2>&1 ) &
done < "$list"
wait
n=0; while read -r p f; do
  [ -n "$p" ] || continue
  n=$((n + 1))
  o="$OUT/$p--$(basename "$f" .R).txt"
  hit=$(grep -a "^RESULT" "$o" | tail -1)
  if [ -n "$hit" ]; then echo "$hit" >> "$LOG"; else
    echo "NO RESULT LINE for $p $f" >> "$LOG"; tail -5 "$o" >> "$LOG"; fi
done < "$list"
echo "DONE $tag $n files" >> "$LOG"
echo "DONE $tag $n files"
