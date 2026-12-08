#!/usr/bin/env bash
# second queue, after the first driver ends (one R process at a time)
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
D=C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/reviews
O=$D/compoisk-rv-out
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
until grep -q "RV DRIVER DONE" $O/driver.txt; do sleep 10; done
run() { # name outfile [arm]
  echo "== $1 ${3:-} $(date)" >> $O/driver2.txt
  RV_ARM=${3:-after} "$RS" "$D/compoisk-rv-$1.R" > "$O/$2" 2>&1
  echo "   exit $? $(date)" >> $O/driver2.txt
}
run 5 rv5-after.txt after
run 5 rv5-before.txt before
run 7 rv7.txt
run 6 rv6-before.txt before
run 6 rv6-after.txt after
echo "RV DRIVER2 DONE $(date)" >> $O/driver2.txt
