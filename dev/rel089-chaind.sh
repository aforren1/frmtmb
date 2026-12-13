#!/usr/bin/env bash
# The machine rebooted on 2026-12-10 at 23:34, inside dev/rel089-chain.sh's
# sess phase, after the 27 plain sessions and before the gated ones, and
# before dev/rel089-chainc.sh began. This driver runs what was left, in
# order, at most two R processes at a time: the gated sessions and their
# summary, the chain's check, docs and survey phases, then chain C. The
# partial gated session logs moved to dev/release/rel0.89.0g-sessions-reboot.
# Final line "CHAIND END" in dev/rel089-log/chaind-run.txt.
#   bash dev/rel089-chaind.sh
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/rel089-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r30
export GIT_OPTIONAL_LOCKS=0
L=dev/rel089-log
note() { echo "$(date '+%F %T') CHAIN $*" >> $L/chain.txt; }
note "restart after reboot: gated sessions, check, docs, survey, chain C"
NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true FRMTMB_DRMTMB_FIT_TESTS=true \
  FRMTMB_FUZZ=true FRMTMB_SCALE_TESTS=true \
  bash dev/release/run-sessions.sh rel0.89.0g 2 > $L/sessions-gated.txt 2>&1
bash dev/rel089-sessions-sum.sh rel0.89.0g > $L/sessions-rel0.89.0g-sum.txt 2>&1
note "phase sess end (gated after reboot): $(tail -1 dev/release/rel0.89.0g.log)"
bash dev/rel089-chain.sh check docs survey > $L/chain-run2.txt 2>&1
tail -1 $L/chain-run2.txt
# chain C waits on a PID; this one has ended by construction
bash dev/rel089-chainc.sh 999999 > $L/chainc.txt 2>&1
tail -1 $L/chainc.txt
echo "CHAIND END $(date '+%F %T')"
