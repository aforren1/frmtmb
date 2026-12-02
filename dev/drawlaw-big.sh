#!/usr/bin/env bash
# Lane drawlaw, fix round 1: dev/drawlaw-big.R, base and the fr1 library,
# n 5000, 20000 and 50000, one R process at a time.
cd C:/Users/adf44/source/r/frmtmb-wt-drawlaw || exit 1
for n in 5000 20000 50000; do
  bash dev/drawlaw-run.sh dev/drawlaw-out/big-base-$n.txt dev/drawlaw-big.R base $n
  bash dev/drawlaw-run.sh dev/drawlaw-out/big-fr1-$n.txt dev/drawlaw-big.R \
    C:/Users/adf44/source/r/wt-drawlaw-lib-fr1 $n
done
grep -h "^n " dev/drawlaw-out/big-*.txt
