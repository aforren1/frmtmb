#!/usr/bin/env bash
# Lane drawlaw, fix round 1: the review's heavy-tail cases and pool
# probe, and this lane's fires and cost, on the fr1 library, one R
# process at a time.
cd C:/Users/adf44/source/r/frmtmb-wt-drawlaw || exit 1
L=C:/Users/adf44/source/r/wt-drawlaw-lib-fr1
for c in pglmm lognormal2 lognormal gamma negbin poisx weibull zinb zip; do
  bash dev/drawlaw-run.sh dev/drawlaw-out/fr1-heavy-$c.txt \
    dev/reviews/drawlaw-rv-heavy.R $L $c 1 20
done
bash dev/drawlaw-run.sh dev/drawlaw-out/fr1-pool.txt \
  dev/reviews/drawlaw-rv-pool.R $L fr1
bash dev/drawlaw-run.sh dev/drawlaw-out/fr1-fires.txt dev/drawlaw-fires.R $L \
  slpw:12 S0.1:14
bash dev/drawlaw-run.sh dev/drawlaw-out/fr1-cost.txt dev/drawlaw-cost.R $L R1 R2
echo FR1A DONE
