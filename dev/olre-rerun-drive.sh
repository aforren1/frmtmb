#!/usr/bin/env bash
# After the review fixes: re-roxygenize (one R process), then every test
# file that names olre, weights with sigma, or mo() (job list
# dev/olre-out/rerun-jobs.txt), one file per process, two at a time.
# Last line: OLRE RERUN DONE
cd /c/Users/adf44/source/r/frmtmb-wt-olre || exit 1
export NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-olre-lib"
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-olre/dev/stan-cache
echo "START $(date +%T)"
bash dev/fitcorpus/rscript.sh dev/olre-roxy.R > dev/olre-out/roxy2.log 2>&1
echo "ROXY rc=$? $(date +%T)"
bash dev/olre-run-par.sh rerun dev/olre-out/rerun-jobs.txt 2 > dev/olre-out/rerun-driver.log 2>&1
echo "RERUN $(tail -n 1 dev/olre-out/rerun.log) $(date +%T)"
echo "OLRE RERUN DONE $(date +%T)"
