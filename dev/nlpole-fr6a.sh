#!/usr/bin/env bash
# Lane nlpole fix round 6: test-fit-restart.R and the warning texts
# (dev/nlpole-probe11.R) on install 23, two R processes at a time.
# Logs dev/nlpole-out/fr6/.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/nlpole-out/fr6
NLPOLE_ARM=after "$RS" dev/nlpole-testfile.R tests/testthat/test-fit-restart.R \
  > $O/t-fit-restart-after23.txt 2>&1 &
"$RS" dev/nlpole-probe11.R loose60,loose50 > $O/probe11-loose.txt 2>&1 &
wait
"$RS" dev/nlpole-probe11.R t2,outlier > $O/probe11-t2.txt 2>&1 &
"$RS" dev/nlpole-probe11.R pair,triple,edge,pois > $O/probe11-pair.txt 2>&1 &
wait
echo "FR6A DONE"
