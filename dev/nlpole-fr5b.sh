#!/usr/bin/env bash
# Lane nlpole fix round 5: the rounding designs on install 22, one R
# process. Log dev/nlpole-out/fr5/ulp-after22.txt.
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
NLPOLE_ARM=after "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" \
  dev/nlpole-ulp.R > dev/nlpole-out/fr5/ulp-after22.txt 2>&1
echo "FR5B DONE"
