#!/bin/bash
# Reviewer of lane nlpole2: interleaved arms of nlpole2-rv-chain.R.
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
S=/c/Users/adf44/source/r/frmtmb-wt-nlpole2/dev/reviews/nlpole2-rv-chain.R
for np in 3 4; do for s in 1 2 3 4 5; do
  if [ $((s % 2)) -eq 1 ]; then arms="before after"; else arms="after before"; fi
  for a in $arms; do RV_ARM=$a "$R" $S $np $s 2>&1 | grep -E "CHAIN|MSG|Error"; done
done; done
echo CHAINDONE
