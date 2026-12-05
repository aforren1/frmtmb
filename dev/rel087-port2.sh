#!/usr/bin/env bash
# Second pass of the ported suite in the copy (dev/rel087-port.sh made it):
# bin 1's records stand; the ledger (with the verdicts of 2.24.0's new
# rows), gen and guards, then bin 2. brmsport-suite.R's release check now
# compares an unnamed version (read.dcf() keeps the field name, so
# identical() refused brms 2.24.0 itself).
#   bash dev/rel087-port2.sh > dev/rel087-log/port2-driver.txt 2>&1
set -u
C=/c/Users/adf44/source/r/rel087-porttree
export REL087_ROOT=C:/Users/adf44/source/r/rel087-porttree
export REC_JOBS=1
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/stan-cache
bash "$C/dev/rel087-ledger.sh" ledger; echo "ledger step exit $?"
bash "$C/dev/rel087-ledger.sh" gen; echo "gen step exit $?"
bash "$C/dev/rel087-bin2.sh" all; echo "bin2 script exit $?"
echo "PORT2 DRIVER END $(date '+%F %T')"
