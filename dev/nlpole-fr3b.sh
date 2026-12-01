#!/usr/bin/env bash
# Lane nlpole fix round 3: the first short check's carried designs and
# the lane's own carried sets, two R processes at a time.
# Logs dev/nlpole-out/fr3/.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/nlpole-out/fr3
"$RS" dev/reviews/nlpole-short-carried.R loose,clusters > $O/short-carried-a.txt 2>&1 &
"$RS" dev/reviews/nlpole-short-carried.R small > $O/short-carried-b.txt 2>&1 &
wait
"$RS" dev/reviews/nlpole-short-carried.R student > $O/short-carried-c.txt 2>&1 &
"$RS" dev/reviews/nlpole-short-carried.R pois,binom > $O/short-carried-d.txt 2>&1 &
wait
"$RS" dev/nlpole-carried.R many,small > $O/carried-many.txt 2>&1 &
"$RS" dev/nlpole-carried.R one > $O/carried-one.txt 2>&1 &
wait
echo "FR3B DONE"
