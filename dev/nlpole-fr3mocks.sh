#!/usr/bin/env bash
# Lane nlpole fix round 3: every mock of dev/nlpole-mockrun2.R, two at a
# time. Logs dev/nlpole-out/fr3/mock-<name>.txt.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/nlpole-out/fr3
set -- bound nextgain samepoint onerun share carried twopoint rises \
  levelboth sepnopen held8 jumps
while [ $# -gt 0 ]; do
  MOCK=$1 "$RS" dev/nlpole-mockrun2.R > $O/mock-$1.txt 2>&1 &
  if [ $# -gt 1 ]; then
    MOCK=$2 "$RS" dev/nlpole-mockrun2.R > $O/mock-$2.txt 2>&1 &
    shift
  fi
  shift
  wait
done
echo "FR3 MOCKS DONE"
