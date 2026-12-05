#!/usr/bin/env bash
# Third pass of the ported suite in the copy: bin 2's steps after its
# record (dev/rel087-bin2.sh post), now that bin 2T's targets hold brms
# 2.24.0's two new bayes_R2() assertions (brmsfit-methods:117 and 121).
#   bash dev/rel087-port3.sh > dev/rel087-log/port3-driver.txt 2>&1
set -u
C=/c/Users/adf44/source/r/rel087-porttree
export REL087_ROOT=C:/Users/adf44/source/r/rel087-porttree
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/stan-cache
bash "$C/dev/rel087-bin2.sh" post; echo "bin2 post script exit $?"
echo "PORT3 DRIVER END $(date '+%F %T')"
