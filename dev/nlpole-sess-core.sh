#!/usr/bin/env bash
# Lane nlpole: each package's suite in one R session, forward, reverse
# and preload (dev/release/run-sessions.sh), 2 sessions at a time, the
# lane's library first. Log dev/release/nlpole-sessions.log (core rerun: nlpole-sess-core.log).
#   bash dev/nlpole-sessions.sh [package ...]
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
export NOT_CRAN=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-nlpole-lib
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-nlpole/dev/stan-cache
bash dev/release/run-sessions.sh nlpole-sess-core 2 frmtmb
