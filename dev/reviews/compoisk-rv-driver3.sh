#!/usr/bin/env bash
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
D=C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/reviews
O=$D/compoisk-rv-out
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
until grep -q "RV DRIVER2 DONE" $O/driver2.txt 2>/dev/null; do sleep 10; done
echo "== 4 $(date)" >> $O/driver3.txt
"$RS" "$D/compoisk-rv-4.R" > "$O/rv4b.txt" 2>&1
echo "   exit $? $(date)" >> $O/driver3.txt
echo "RV DRIVER3 DONE $(date)" >> $O/driver3.txt
