#!/bin/bash
# Lane nlpole2: ulp draws (after) and the 20-seed acceptance of item 1
# (expb, hill, logb; before and after), two R processes at a time.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole2
R=dev/nlpole2-r.sh
O=dev/nlpole2-out
bash $R $O/ulp-after.txt dev/nlpole2-ulp.R &
NLPOLE2_ARM=before bash $R $O/acc20-before.txt dev/nlpole2-repro.R expb,hill,logb 1:20
wait
bash $R $O/acc20-after.txt dev/nlpole2-repro.R expb,hill,logb 1:20 &
NLPOLE2_ARM=before bash $R $O/past-before.txt dev/nlpole2-other.R past,two 1:20
wait
bash $R $O/past-after.txt dev/nlpole2-other.R past,two 1:20
echo "ACC1 DONE"
