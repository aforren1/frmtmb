#!/usr/bin/env bash
# Lane routeb: the ulp perturbations of dev/routeb-ulp.R, one R process
# at a time. Usage: nohup bash dev/routeb-ulprun.sh <tag> <arm> > dev/routeb-log/ulprun-<tag>.log 2>&1 &
tag=$1
arm=$2
cd /c/Users/adf44/source/r/frmtmb-wt-routeb || exit 1
L=dev/routeb-log
echo "START $(date)"
for spec in "bnd c(1,3,5)" "int 2" "stall 1" "near0 1"; do
  set -- $spec
  bash dev/routeb-r.sh $L/ulp-$1-$arm-$tag.log dev/routeb-ulp.R $arm $1 "$2" 0:20
  echo "$1 $(tail -1 $L/ulp-$1-$arm-$tag.log) $(date)"
done
echo "ULPRUN DONE $(date)"
