#!/usr/bin/env bash
# After dev/rel088-stage3.sh (msys PID $1): install the tree with the cost
# edits (roxygen writes their man/ pages), the docs check (roxygen again,
# installed code against the tree, pkgdown, the sites), R CMD check
# --as-cran of frmtmb (its shipped bytes differ from lane routeb's tree by
# the cost edits), the byte comparison with routeb's tree and the
# provenance grep. Final line "STAGE3B END".
#   bash dev/rel088-stage3b.sh <pid>
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel088 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
L=dev/rel088-log
while kill -0 "$1" 2>/dev/null; do sleep 30; done
echo "stage3 ended $(date '+%F %T')"
bash dev/rel088-install.sh C:/Users/adf44/source/r/rellib-r28 > $L/install-6.txt 2>&1
grep -E "^[<>]|unchanged|CHANGED|ERROR|INSTALL DONE|^frmtmb " $L/install-6.txt
bash dev/rel088-docs-check.sh > $L/docs-check-3.txt 2>&1
head -12 $L/docs-check-3.txt | cut -c1-110; grep -E "PKGDOWN|DOCS|build-docs" $L/docs-check-3.txt | sort -u
bash dev/rel088-check.sh frmtmb > $L/check-3.txt 2>&1
cat $L/check-3.txt
grep -E "\[ FAIL" dev/rel088-check/frmtmb/frmtmb.Rcheck/tests/testthat.Rout | tail -1
bash dev/rel088-rbequal.sh > $L/rbequal-3.txt 2>&1; tail -9 $L/rbequal-3.txt
bash dev/rel088-provgrep.sh > $L/provgrep-4.txt 2>&1; tail -1 $L/provgrep-4.txt
grep -v '^PROVGREP\|^WIDE R/compat.R' $L/provgrep-4.txt | cut -c1-160
echo "STAGE3B END $(date '+%F %T')"
