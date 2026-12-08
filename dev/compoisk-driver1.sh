#!/usr/bin/env bash
# Detached driver, round 1 of measurements: two queues at once.
WT=C:/Users/adf44/source/r/frmtmb-wt-compoisk
O=$WT/dev/compoisk-out
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
qa() {
  "$RS" "$WT/dev/compoisk-ref.R" > "$O/ref.txt" 2>&1
  COMPOISK_ARM=after "$RS" "$WT/dev/compoisk-acc.R" > "$O/acc-after.txt" 2>&1
  COMPOISK_ARM=before "$RS" "$WT/dev/compoisk-acc.R" > "$O/acc-before.txt" 2>&1
  COMPOISK_ARM=after "$RS" "$WT/dev/compoisk-window.R" > "$O/window-after.txt" 2>&1
  COMPOISK_ARM=before "$RS" "$WT/dev/compoisk-window.R" > "$O/window-before.txt" 2>&1
  echo "QUEUE A DONE"
}
qb() {
  COMPOISK_ARM=after "$RS" "$WT/dev/compoisk-fit.R" > "$O/fit-after.txt" 2>&1
  COMPOISK_ARM=before "$RS" "$WT/dev/compoisk-fit.R" > "$O/fit-before.txt" 2>&1
  COMPOISK_ARM=after "$RS" "$WT/dev/compoisk-cost.R" > "$O/cost-after.txt" 2>&1
  COMPOISK_ARM=before "$RS" "$WT/dev/compoisk-cost.R" > "$O/cost-before.txt" 2>&1
  echo "QUEUE B DONE"
}
qa &
qb &
wait
echo "DRIVER1 DONE"
