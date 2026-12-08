#!/usr/bin/env bash
# Lane slopes2, fix round: install; the changed test files; (a) and (b),
# the default against the best of four fits on the review's sweep and the
# lane designs, both libraries at once; (c) cost, both at once; the joint
# read at 3510 parameters, both at once; the summaries. Two R processes
# at most.
# Usage: nohup bash dev/slopes2-msrun.sh <tag> > dev/slopes2-log/msrun-<tag>.log 2>&1 &
tag=$1
cd /c/Users/adf44/source/r/frmtmb-wt-slopes2 || exit 1
L=dev/slopes2-log
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
echo "START $(date)"
out=$(bash dev/slopes2-install.sh $tag)
echo "$out"
case "$out" in *"exit 0"*) ;; *) echo "MSRUN FAILED at install"; exit 1;; esac
grep -q "ROX DONE" $L/rox-$tag.log || { echo "MSRUN FAILED at roxygen"; exit 1; }
set -- test-autoscale.R test-slope-center.R test-ranef-centered.R \
  test-se-reparam-reml.R test-interop.R test-marginaleffects-re.R
while [ $# -gt 0 ]; do
  bash dev/slopes2-tf.sh lib frmtmb tests/testthat/$1 $L/t-$1-$tag.log &
  if [ $# -gt 1 ]; then
    bash dev/slopes2-tf.sh lib frmtmb tests/testthat/$2 $L/t-$2-$tag.log &
    shift
  fi
  shift
  wait
done
echo "TESTS DONE $(date)"
for set in sweep lane; do
  seeds="1:20"; [ $set = lane ] && seeds="1:40"
  rm -f $L/ms-$set-base-$tag.tsv $L/ms-$set-lib-$tag.tsv
  "$RS" dev/slopes2-ms.R base $L/ms-$set-base-$tag.tsv $set $seeds > $L/ms-$set-base-$tag.log 2>&1 &
  "$RS" dev/slopes2-ms.R lib $L/ms-$set-lib-$tag.tsv $set $seeds > $L/ms-$set-lib-$tag.log 2>&1 &
  wait
  "$RS" dev/slopes2-mssum.R $L/ms-$set-base-$tag.tsv $L/ms-$set-lib-$tag.tsv > $L/mssum-$set-$tag.txt 2>&1
  echo "MS $set"; cat $L/mssum-$set-$tag.txt
done
rm -f $L/mscost-base-$tag.tsv $L/mscost-lib-$tag.tsv
"$RS" dev/slopes2-mscost.R base $L/mscost-base-$tag.tsv > $L/mscost-base-$tag.log 2>&1 &
"$RS" dev/slopes2-mscost.R lib $L/mscost-lib-$tag.tsv > $L/mscost-lib-$tag.log 2>&1 &
wait
"$RS" dev/slopes2-mscostsum.R $L/mscost-base-$tag.tsv $L/mscost-lib-$tag.tsv > $L/mscostsum-$tag.txt 2>&1
echo "COST"; cat $L/mscostsum-$tag.txt
"$RS" dev/reviews/slopes2-rv-cost.R base 4000 > $L/rvcost-base-$tag.log 2>&1 &
"$RS" dev/reviews/slopes2-rv-cost.R lib 4000 > $L/rvcost-lib-$tag.log 2>&1 &
wait
echo "JOINT"; grep -h "first\|RDS\|vs twin\|joint parameters" $L/rvcost-base-$tag.log $L/rvcost-lib-$tag.log
echo "MSRUN DONE $(date)"
