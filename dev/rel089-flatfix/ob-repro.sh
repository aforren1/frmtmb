#!/usr/bin/env bash
# rel089 flat fix, tier findings item 2: the three files that fail or warn
# under OpenBLAS, on OpenBLAS 0.3.32 with LAPACK (CORETYPE unset), as
# dev/rel089-ob.sh runs them, 2 at a time.
#   bash dev/rel089-flatfix/ob-repro.sh <run> <config>
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/rel089-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r30
unset OPENBLAS_CORETYPE
bash dev/ciharden-scan.sh "$1" "$2" base 2 dev/rel089-flatfix/${3:-ob3.jobs}
grep -h DETAIL dev/ciharden-log/$1-suite/*.txt | cut -c1-400
echo "REPRO END"
