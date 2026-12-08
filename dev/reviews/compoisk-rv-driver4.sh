#!/usr/bin/env bash
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
D=C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/reviews
O=$D/compoisk-rv-out
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
until grep -q "RV DRIVER3 DONE" $O/driver3.txt 2>/dev/null; do sleep 10; done
echo "== 8 $(date)" >> $O/driver4.txt
"$RS" "$D/compoisk-rv-8.R" > "$O/rv8.txt" 2>&1
echo "   exit $? $(date)" >> $O/driver4.txt
echo "RV DRIVER4 DONE $(date)" >> $O/driver4.txt
