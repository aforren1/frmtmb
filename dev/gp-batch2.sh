#!/usr/bin/env bash
# Lane gp: second batch, one R process after another.
cd C:/Users/adf44/source/r/frmtmb-wt-gp
O=dev/gp-out
bash dev/gp-r.sh dev/gp-reml-draw.R $O/reml-base-pois.txt base poisson
bash dev/gp-r.sh dev/gp-reml-draw.R $O/reml-lane-pois.txt lane poisson
bash dev/gp-r.sh dev/gp-gsproto.R $O/gsproto4-1to10.txt base 1:10 0.4444,0.6667,1.5,2.25
bash dev/gp-r.sh dev/gp-gsproto.R $O/gsproto4i15-1to10.txt base 1:10 0.4444,0.6667,1.5,2.25 mix,wig,two,smooth,step 40,80,160 15
for i in 1 2 3 4; do bash dev/gp-r.sh dev/gp-exact1.R $O/ex1-lane3-$i.txt lane q$i; done
echo done > $O/batch2.done
