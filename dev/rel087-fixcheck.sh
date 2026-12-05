#!/usr/bin/env bash
# Checks after the fix round of the 0.87.0 release review (F1, F2, L1 to
# L5: text only, one roxygen line in R/families.R): roxygen over all nine
# packages moves no file (frmtmb-draws-deprecated.Rd restored as in
# dev/rel087-install.sh), installed code equals the tree,
# check_pkgdown(), and test-codemeta.R. One R process at a time.
#   bash dev/rel087-fixcheck.sh > dev/rel087-log/fixcheck.txt 2>&1
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel087 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export REL087_LIB=C:/Users/adf44/source/r/rellib-r26 NOT_CRAN=true
export R_LIBS="$REL087_LIB;C:/Users/adf44/source/r/uplib-r87;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export RSTUDIO_PANDOC="C:\Program Files\RStudio\resources\app\bin\quarto\bin\tools"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
L=dev/rel087-log
snap() { find man NAMESPACE extensions/*/man extensions/*/NAMESPACE -type f | sort | xargs md5sum; }
snap > $L/fix-md5-1.txt
"$RS" dev/rel087-rox.R frmtmb frmtmb.eam frmtmb.latent frmtmb.ode frmtmb.survival \
  frmtmb.spatial frmtmb.coupling frmtmb.sample frmtmb.learn > $L/fix-rox.txt 2>&1
dd=extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd
if ! cmp -s <(git show 51f65ffe:$dd) <(tr -d '\r' < $dd); then
  git show 51f65ffe:$dd | sed 's/$/\r/' > $dd; echo "restored $dd"
fi
snap > $L/fix-md5-2.txt
echo "files whose roxygen output moved: $(diff $L/fix-md5-1.txt $L/fix-md5-2.txt | grep -c '^>')"
"$RS" dev/rel087-installed.R > $L/fix-installed.txt 2>&1
cut -c1-110 $L/fix-installed.txt | grep -E 'compared|differ'
"$RS" dev/rel087-pkgdown.R > $L/fix-pkgdown.txt 2>&1
grep PKGDOWN $L/fix-pkgdown.txt
printf 'frmtmb tests/testthat/test-codemeta.R\n' > $L/fix.jobs
ROUND_BASE=$REL087_LIB bash dev/ciharden-scan.sh r087-fix ref C:/Users/adf44/source/r/uplib-r87 1 $L/fix.jobs
cat dev/ciharden-log/r087-fix.sum
echo "FIXCHECK END $(date '+%F %T')"
