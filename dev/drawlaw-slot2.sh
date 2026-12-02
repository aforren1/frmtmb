#!/usr/bin/env bash
# Lane drawlaw: the measurements of the second R slot, one at a time,
# while the suite runs in the first.
cd C:/Users/adf44/source/r/frmtmb-wt-drawlaw || exit 1
L=C:/Users/adf44/source/r/wt-drawlaw-lib
bash dev/drawlaw-run.sh dev/drawlaw-out/ulp-ref.txt dev/drawlaw-ulp.R $L ref
bash dev/drawlaw-run.sh dev/drawlaw-out/hm-lane.txt dev/drawlaw-hm.R $L \
  p28 mix mix40p mix40g sweep zip wb gglm gglmm kd
for d in mixture_gaussian:boundary mixture_poisson:boundary \
         mixture_cumulative:interior; do
  t=${d%%:*}
  bash dev/drawlaw-run.sh dev/drawlaw-out/mc-$t-base.txt dev/drawlaw-mixcov.R \
    base $d 1:40 1000 dev/drawlaw-out/mc-$t-base.tsv
  bash dev/drawlaw-run.sh dev/drawlaw-out/mc-$t-lane.txt dev/drawlaw-mixcov.R \
    $L $d 1:40 1000 dev/drawlaw-out/mc-$t-lane.tsv
done
bash dev/drawlaw-ob.sh > dev/drawlaw-out/ob-driver.txt 2>&1
echo SLOT2 DONE
