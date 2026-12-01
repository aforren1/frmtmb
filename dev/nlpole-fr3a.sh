#!/usr/bin/env bash
# Lane nlpole fix round 3: the reviewer's carried designs on the lane's
# install, two R processes at a time. Logs dev/nlpole-out/fr3/.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/nlpole-out/fr3
"$RS" dev/reviews/nlpole-short2-carried2.R pair,t2 > $O/carried2-pair.txt 2>&1 &
"$RS" dev/reviews/nlpole-short2-carried2.R five > $O/carried2-five.txt 2>&1 &
wait
"$RS" dev/reviews/nlpole-short2-probe15.R > $O/probe15.txt 2>&1 &
"$RS" dev/reviews/nlpole-short2-carried2.R cost > $O/carried2-cost.txt 2>&1 &
wait
echo "FR3A DONE"
