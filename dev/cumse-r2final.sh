#!/usr/bin/env bash
# Lane cumse, fix round 2: the measurements of the "Fix round 2" section on
# the final build, two R processes at a time, logs dev/cumse-out/r2f-*.
#   bash dev/cumse-r2final.sh
cd C:/Users/adf44/source/r/frmtmb-wt-cumse
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export OPENBLAS_NUM_THREADS=4
O=dev/cumse-out
OB=dev/ciharden-out
run2() {
  ( eval "$1" ) &
  ( eval "$2" ) &
  wait
}
run2 "\"$RS\" dev/cumse-f1draws.R lane 1 0:19 at > $O/r2f-f1draws-ref.txt 2>&1" \
     "$OB/Rob0.3.26-lapack/bin/x64/Rscript.exe dev/cumse-f1draws.R lane 1 0:19 at > $O/r2f-f1draws-ob26.txt 2>&1"
run2 "$OB/Rob0.3.32-lapack/bin/x64/Rscript.exe dev/cumse-f1draws.R lane 1 0:19 at > $O/r2f-f1draws-ob32.txt 2>&1" \
     "\"$RS\" dev/reviews/cumse-review-cum7b.R lane 1:8 > $O/r2f-cum7b-lane.txt 2>&1"
run2 "for k in 0 2 7; do \"$RS\" dev/cumse-r2noise.R lane cum7 1 \$k; done > $O/r2f-noise-cum7.txt 2>&1" \
     "for c in sd0 cor; do \"$RS\" dev/cumse-r2noise.R lane \$c; done > $O/r2f-noise-other.txt 2>&1; \"$RS\" dev/cumse-r2noise.R lane cum5 2 >> $O/r2f-noise-other.txt 2>&1"
run2 "\"$RS\" dev/reviews/cumse-short-flat.R lane g1 1:4 > $O/r2f-flat-g1.txt 2>&1; \"$RS\" dev/reviews/cumse-short-flat.R lane g5 1:2 > $O/r2f-flat-g5.txt 2>&1; \"$RS\" dev/reviews/cumse-short-flat.R lane c1 'c(1,3,4)' > $O/r2f-flat-c1.txt 2>&1; \"$RS\" dev/reviews/cumse-short-alias.R lane 1:3 > $O/r2f-alias.txt 2>&1" \
     "\"$RS\" dev/reviews/cumse-short-flat.R lane c5 3 > $O/r2f-flat-c5.txt 2>&1; \"$RS\" dev/reviews/cumse-short-flat.R lane i4915 2 > $O/r2f-flat-i4915.txt 2>&1; \"$RS\" dev/reviews/cumse-short-flat.R lane cor 2 > $O/r2f-flat-cor.txt 2>&1"
rm -rf $O/r2trace
bash dev/cumse-r2trace.sh > $O/r2f-trace.txt 2>&1
echo R2FINAL DONE
