#!/usr/bin/env bash
# Lane nlpole: the plain tier of core and the eight extensions, one test
# file per R process, 2 at a time (dev/release/run-par.sh), the lane's
# library first. Log dev/release/nlpole-plain14.log (fix round 1, final build), per-file logs in
# dev/release/nlpole-plain14-files/.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
export NOT_CRAN=true
export FRMTMB_RELLIB=C:/Users/adf44/source/r/wt-nlpole-lib
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-nlpole/dev/stan-cache
bash dev/release/run-par.sh nlpole-plain14 dev/nlpole-plain.jobs 2
