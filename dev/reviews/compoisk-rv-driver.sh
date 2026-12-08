#!/usr/bin/env bash
# review jobs one after another (one R process at a time)
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
D=C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/reviews
O=$D/compoisk-rv-out
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
run() { # name outfile [arm]
  echo "== $1 ${3:-} $(date)" >> $O/driver.txt
  RV_ARM=${3:-after} "$RS" "$D/compoisk-rv-$1.R" > "$O/$2" 2>&1
  echo "   exit $? $(date)" >> $O/driver.txt
}
run 1b rv1b.txt
run 2 rv2-before-1.txt before
run 2 rv2-after-1.txt after
run 3 rv3.txt
run 4 rv4.txt
run 2 rv2-before-2.txt before
run 2 rv2-after-2.txt after
echo "RV DRIVER DONE $(date)" >> $O/driver.txt
