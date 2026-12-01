#!/usr/bin/env bash
# Lane nlpole fix round 6: the toponly mock and the rounding designs on
# install 23, side by side. Logs dev/nlpole-out/fr6/.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/nlpole-out/fr6
MOCK=toponly "$RS" dev/nlpole-mockrun2.R > $O/mock-toponly.txt 2>&1 &
NLPOLE_ARM=after "$RS" dev/nlpole-ulp.R > $O/ulp-after23.txt 2>&1 &
wait
echo "FR6B DONE"
