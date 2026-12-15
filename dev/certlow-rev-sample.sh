#!/usr/bin/env bash
# Reviewer: traced runs of a sample of the suite files with flat SE losses, two at a time
cd C:/Users/adf44/source/r/frmtmb-wt-certlow
run() { p=$1; f=$2; b=$(basename $f .R); bash dev/certlow-rev-one.sh rev $p $f dev/certlow-rev-out/s-$p-$b.tsv > dev/certlow-rev-out/s-$p-$b.log 2>&1; echo "DONE $p $b $(grep RESULT dev/certlow-rev-out/s-$p-$b.log)"; }
export -f run
xargs -P 2 -L 1 bash -c 'run "$0" "$1"' < dev/certlow-rev-sample.txt
echo SAMPLE-ALL-DONE
