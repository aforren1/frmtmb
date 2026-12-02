#!/usr/bin/env bash
# Lane gp: the first batch of probes, one R process after another.
WT=C:/Users/adf44/source/r/frmtmb-wt-gp
cd $WT
O=dev/gp-out
bash dev/gp-install.sh $WT $O/install2.txt
bash dev/gp-r.sh dev/gp-gsprof.R $O/gsprof-base-step80s5.txt base 5 80 step
bash dev/gp-r.sh dev/gp-sepgp.R $O/sepgp-base.txt base
bash dev/gp-r.sh dev/gp-sepgp.R $O/sepgp-lane.txt lane
bash dev/gp-r.sh dev/gp-exact.R $O/exact-base-probe.txt base probe
bash dev/gp-r.sh dev/gp-exact.R $O/exact-base-fresh.txt base fresh
bash dev/gp-r.sh dev/gp-exact.R $O/exact-lane-probe.txt lane probe
bash dev/gp-r.sh dev/gp-exact.R $O/exact-lane-fresh.txt lane fresh
bash dev/gp-r.sh dev/gp-infl.R $O/infl-base.txt base
bash dev/gp-r.sh dev/gp-infl.R $O/infl-lane.txt lane
bash dev/gp-r.sh dev/gp-reml-draw.R $O/reml-base-gauss.txt base gaussian
bash dev/gp-r.sh dev/gp-reml-draw.R $O/reml-base-pois.txt base poisson
echo BATCH1 DONE > $O/batch1.done
for i in 1 2 3 4 5 6 7 8 9 10 11 12; do
  bash dev/gp-r.sh dev/gp-exact1.R $O/ex1-base-$i.txt base p$i
  bash dev/gp-r.sh dev/gp-exact1.R $O/ex1-lane-$i.txt lane p$i
done
echo BATCH1B DONE > $O/batch1b.done
