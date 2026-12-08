#!/usr/bin/env bash
# Detached driver: the Rmpfr reference grid (one R process).
WT=C:/Users/adf44/source/r/frmtmb-wt-compoisk
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
"$RS" "$WT/dev/compoisk-ref.R" > "$WT/dev/compoisk-out/ref.txt" 2>&1
echo "DRIVER-REF DONE exit=$?"
