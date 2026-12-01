#!/usr/bin/env bash
# Lane nlpole: the review of lane nlband's LOW cases (5216) on one arm:
# nlband-review-fits.R edge, visits, two, jitter, dense; and
# nlband-review-extra.R double. Logs dev/nlpole-out/low-<tag>-*.txt.
#   bash dev/nlpole-low.sh <before|after> <tag>
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
arm="$1"; tag="$2"
NLPOLE_ARM=$arm "$RS" dev/nlpole-run-nlband.R dev/reviews/nlband-review-fits.R \
  edge,visits,two,jitter,dense > dev/nlpole-out/low-$tag-fits.txt 2>&1
NLPOLE_ARM=$arm "$RS" dev/nlpole-run-nlband.R \
  dev/reviews/nlband-review-extra.R double > dev/nlpole-out/low-$tag-double.txt 2>&1
echo "LOW DONE $tag"
