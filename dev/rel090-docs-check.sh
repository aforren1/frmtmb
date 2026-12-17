#!/usr/bin/env bash
# The docs at the end: roxygen once more over all nine packages, whose diff must be
# empty; installed code against the tree; check_pkgdown() for the reference indexes;
# the nine sites built into a gitignored folder.
set -u
# Ran early in a free slot, so the chain skips it.
if [ -f C:/Users/adf44/source/r/frmtmb-wt-r90merge/dev/rel090-log/docs-check-early.txt ] && [ -z "${REL090_FORCE:-}" ]; then
  echo "ran early: dev/rel090-log/docs-check-early.txt"; exit 0
fi
. C:/Users/adf44/source/r/frmtmb-wt-r90merge/dev/rel090-env.sh
ROOT=C:/Users/adf44/source/r/frmtmb-wt-r90merge
cd "$ROOT" || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
L=dev/rel090-log
LIB=C:/Users/adf44/source/r/rellib-r32
export R_LIBS="$LIB;C:/Users/adf44/AppData/Local/R/win-library/4.6"
export RSTUDIO_PANDOC="C:\\Program Files\\RStudio\\resources\\app\\bin\\quarto\\bin\\tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:$PATH"
export REL090_LIB="$LIB" NOT_CRAN=true
snap() { find man NAMESPACE extensions/*/man extensions/*/NAMESPACE -type f | sort | xargs md5sum | sed 's/\*//'; }
snap > $L/doc-md5-1.txt
"$RS" dev/rel090-rox.R frmtmb frmtmb.eam frmtmb.latent frmtmb.ode frmtmb.survival frmtmb.spatial frmtmb.coupling frmtmb.sample frmtmb.learn > $L/rox-again.txt 2>&1
snap > $L/doc-md5-2.txt
echo "files whose roxygen output moved: $(diff $L/doc-md5-1.txt $L/doc-md5-2.txt | grep -c '^>')"
diff $L/doc-md5-1.txt $L/doc-md5-2.txt | head -6
# roxygen writes frmtmb.sample's frmtmb-draws-deprecated.Rd with
# gratia::posterior_samples()'s signature when gratia is in the library,
# where the tracked text (a7d3a6d2) has the package's own: the file is
# kept at a7d3a6d2's bytes, and any other move is reported above
dd=extensions/frmtmb.sample/man/frmtmb-draws-deprecated.Rd
if ! cmp -s <(git show a7d3a6d2:$dd) <(tr -d '\r' < $dd); then
  echo "MOVED $dd:"; diff <(git show a7d3a6d2:$dd) <(tr -d '\r' < $dd)
  git show a7d3a6d2:$dd | sed 's/$/\r/' > $dd
  cmp -s <(git show a7d3a6d2:$dd) <(tr -d '\r' < $dd) && echo "restored $dd to a7d3a6d2"
fi
"$RS" dev/rel090-installed.R > $L/installed.txt 2>&1
cut -c1-110 $L/installed.txt
"$RS" dev/rel090-pkgdown.R > $L/pkgdown.txt 2>&1
grep PKGDOWN $L/pkgdown.txt | cut -c1-140
rm -rf dev/docsci-site-rel090
"$RS" dev/release/build-docs.R --dest=C:/Users/adf44/source/r/frmtmb-wt-r90merge/dev/docsci-site-rel090 > $L/build-docs.txt 2>&1
echo "build-docs exit $?"
tail -5 $L/build-docs.txt | cut -c1-140
echo DOCS-END
