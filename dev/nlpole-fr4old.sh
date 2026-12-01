#!/usr/bin/env bash
# Lane nlpole fix round 4: the new test file on the fix-round-3 build
# (install 20), before the reinstall, to see the two new text
# assertions fail. Log dev/nlpole-out/fr4/t-fit-restart-old20.txt.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
mkdir -p dev/nlpole-out/fr4
NLPOLE_ARM=after "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" \
  dev/nlpole-testfile.R tests/testthat/test-fit-restart.R \
  > dev/nlpole-out/fr4/t-fit-restart-old20.txt 2>&1
echo "OLD DONE"
