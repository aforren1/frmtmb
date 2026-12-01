#!/usr/bin/env bash
# Lane nlpole fix round 5: the new test file on the fix-round-4 build
# (install 21), before the reinstall, to see the two-row clause
# assertion fail. Log dev/nlpole-out/fr5/t-fit-restart-old21.txt.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
mkdir -p dev/nlpole-out/fr5
NLPOLE_ARM=after "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" \
  dev/nlpole-testfile.R tests/testthat/test-fit-restart.R \
  > dev/nlpole-out/fr5/t-fit-restart-old21.txt 2>&1
echo "OLD DONE"
