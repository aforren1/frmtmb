#!/usr/bin/env bash
# After the merged-build cost remeasure (dev/rel088-kt/cost2/): install (roxygen writes the pages
# of the edited help), the docs check (roxygen again, installed code
# against the tree, pkgdown, the sites), the provenance grep, and a dry run
# of the commit script. Final line "COSTRUN END".
#   bash dev/rel088-reviewrun.sh
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel088 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
L=dev/rel088-log
bash dev/rel088-install.sh C:/Users/adf44/source/r/rellib-r28 > $L/install-8.txt 2>&1
grep -E "^[<>]|unchanged|CHANGED|ERROR|INSTALL DONE|^frmtmb " $L/install-8.txt
bash dev/rel088-docs-check.sh > $L/docs-check-5.txt 2>&1
head -12 $L/docs-check-5.txt | cut -c1-110; grep -E "PKGDOWN|DOCS|build-docs" $L/docs-check-4.txt | sort -u
rm -rf dev/docsci-site-rel088
bash dev/rel088-provgrep.sh > $L/provgrep-6.txt 2>&1; tail -1 $L/provgrep-5.txt
grep -v '^PROVGREP\|^WIDE R/compat.R' $L/provgrep-6.txt | cut -c1-160
bash dev/rel088-commit.sh --dry-run > $L/commit-dry-13.txt 2>&1; echo "dry run exit $?"
tail -4 $L/commit-dry-13.txt | cut -c1-250
echo "COSTRUN END $(date '+%F %T')"
