#!/bin/bash
# Lane dcond, punch round 2: the natural-step rebuild of every harm fit
# dev/dcond-harm.R classed "coordinates" (dev/dcond-rebuild.R), one R
# process at a time, then the harm classes again.
cd "$(dirname "$0")/.."
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
awk -F'\t' 'NR > 1 && $NF ~ /^coordinates/ {print $1"\t"$2}' dev/dcond-out/harm.tsv > dev/dcond-out/coord-ids.txt
echo "coordinates rows $(wc -l < dev/dcond-out/coord-ids.txt)"
for src in $(cut -f1 dev/dcond-out/coord-ids.txt | sed 's/#.*//' | sort -u); do
  idx=$(grep "^$src#" dev/dcond-out/coord-ids.txt | cut -f1 | sed 's/.*#//' | sort -nu | paste -sd, -)
  cand=$(grep "^$src#" dev/dcond-out/coord-ids.txt | cut -f2 | sort -u | paste -sd, -)
  echo "START $(date +%T) $src $idx $cand"
  timeout 1800 "$RS" dev/dcond-rebuild.R "tests/testthat/$src.R" "$idx" "$cand" \
    "dev/dcond-out/rebuild-$src.tsv" > "dev/dcond-out/rebuild-$src.log" 2>&1
  echo "END $(date +%T) rc=$? $src"
done
echo "FINAL rebuild $(date +%T)"
