#!/bin/bash
# Reviewer driver: runs R scripts one after another (one R process).
#   bash smallsilent-rv-drv.sh <outprefix> <script> <args...> ;; <script> <args...> ...
# Each job is separated by the token ';;'.
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
D=C:/Users/adf44/source/r/frmtmb-wt-smallsilent/dev/reviews
out=$1; shift
job=()
n=0
run() {
  n=$((n+1))
  "$R" "${job[@]}" > "$D/smallsilent-rv-out-$out-$n.txt" 2>&1
  echo "JOB $n exit $? : ${job[*]}" >> "$D/smallsilent-rv-out-$out-drv.txt"
}
for t in "$@"; do
  if [ "$t" = ";;" ]; then run; job=(); else job+=("$t"); fi
done
[ ${#job[@]} -gt 0 ] && run
echo "DRIVER done" >> "$D/smallsilent-rv-out-$out-drv.txt"
