#!/usr/bin/env bash
# run one review script, detached: bash compoisk-rv-run.sh <name>
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
D=C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/reviews
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" "$D/compoisk-rv-$1.R" > "$D/compoisk-rv-out/rv$1.txt" 2>&1
echo "EXIT $? $(date)" >> "$D/compoisk-rv-out/rv$1.txt"
