#!/usr/bin/env bash
# Lane routeb: the multi-start reference runs, one R process at a time,
# for the given arms (r28, r27, lib), every case set.
# Usage: nohup bash dev/routeb-refrun.sh <tag> <arm>... > dev/routeb-log/refrun-<tag>.log 2>&1 &
tag=$1
shift
cd /c/Users/adf44/source/r/frmtmb-wt-routeb || exit 1
L=dev/routeb-log
echo "START $(date)"
for arm in "$@"; do
  for spec in "bnd 1:5" "smooth c(1:4,11:14)" "prior c(101:106,201:206,301:306)" "oos 1:10"; do
    set -- $spec
    out=$L/ms-$1-$arm-$tag.tsv
    rm -f $out
    bash dev/routeb-r.sh $L/ms-$1-$arm-$tag.log dev/routeb-ms.R $arm $out $1 "$2"
    echo "$arm $1 $(tail -1 $L/ms-$1-$arm-$tag.log) rows $(($(wc -l < $out) - 1)) $(date)"
  done
done
echo "REFRUN DONE $(date)"
