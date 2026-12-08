#!/usr/bin/env bash
# After the once-per-call marginaleffects warning: the review's
# marginaleffects script, the two test files that read it, and R CMD
# check --as-cran of frmtmb. Ends with "DEDUPE DONE".
cd "$(dirname "$0")/.." || exit 1
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
export FRMTMB_RELLIB="C:/Users/adf44/source/r/wt-silent3-lib;C:/Users/adf44/source/r/rellib-r27"
echo "DEDUPE start $(date +%T)"
"$RS" dev/reviews/silent3-rv-me.R after > dev/silent3-rvme-dedupe.log 2>&1
grep -o "WARNING \[[a-zA-Z_]*\]" dev/silent3-rvme-dedupe.log | sort | uniq -c
bash dev/silent3-par.sh dedupe dev/silent3-jobs-dedupe.txt 2
find . -path ./dev -prune -o \( -name "Rplots.pdf" -o -name "testthat-problems.rds" \) -print -exec rm -f {} +
bash dev/silent3-check.sh frmtmb
rm -rf dev/silent3-check/frmtmb/*.Rcheck dev/silent3-check/frmtmb/*.tar.gz
echo "DEDUPE DONE $(date +%T)"
