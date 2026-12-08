#!/usr/bin/env bash
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
D=C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/reviews
O=$D/compoisk-rv-out
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
until grep -q "RV DRIVER4 DONE" $O/driver4.txt 2>/dev/null; do sleep 10; done
echo "== 7c $(date)" >> $O/driver5.txt
"$RS" "$D/compoisk-rv-7c.R" > "$O/rv7c.txt" 2>&1
echo "   exit $? $(date)" >> $O/driver5.txt
echo "== 9 $(date)" >> $O/driver5.txt
"$RS" "$D/compoisk-rv-9.R" > "$O/rv9.txt" 2>&1
echo "   exit $? $(date)" >> $O/driver5.txt
echo "RV DRIVER5 DONE $(date)" >> $O/driver5.txt
