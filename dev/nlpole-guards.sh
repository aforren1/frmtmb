#!/usr/bin/env bash
# Lane nlpole: lane nlband's guard script and the review's bitwise
# section on both arms, one process at a time. Logs in dev/nlpole-out/.
#   bash dev/nlpole-guards.sh <after tag>
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
tag="${1:-after1}"
for arm in before after; do
  t=$([ $arm = before ] && echo before || echo "$tag")
  [ $arm = before ] && [ -s dev/nlpole-out/guard-before.txt ] && continue
  NLPOLE_ARM=$arm "$RS" dev/nlpole-run-nlband.R dev/nlband-guard.R \
    > dev/nlpole-out/guard-$t.txt 2>&1
  NLPOLE_ARM=$arm "$RS" dev/nlpole-run-nlband.R \
    dev/reviews/nlband-review-extra.R bitwise > dev/nlpole-out/bit-$t.txt 2>&1
done
echo "GUARDS DONE"
