#!/usr/bin/env bash
# R CMD check --as-cran of frmtmb after the marginaleffects refusal.
# Ends with "REFUSECHECK DONE".
cd "$(dirname "$0")/.." || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
echo "REFUSECHECK start $(date +%T)"
find . -path ./dev -prune -o \( -name "Rplots.pdf" -o -name "testthat-problems.rds" \) -print -exec rm -f {} +
bash dev/silent3-check.sh frmtmb
grep -n -A3 "NOTE$\|WARNING$\|ERROR$" dev/silent3-check/frmtmb/check.log
rm -rf dev/silent3-check/frmtmb/*.Rcheck dev/silent3-check/frmtmb/*.tar.gz
echo "REFUSECHECK DONE $(date +%T)"
