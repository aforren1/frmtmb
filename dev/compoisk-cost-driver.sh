#!/usr/bin/env bash
# Lane compoisk, fix round: the cost table with the arms alternated case
# by case (before, then after) in one window, two queues at once.
#   nohup bash dev/compoisk-cost-driver.sh > dev/compoisk-out/cost-driver.txt 2>&1 &
# Last line "COST DRIVER DONE".
WT=C:/Users/adf44/source/r/frmtmb-wt-compoisk
O=$WT/dev/compoisk-out
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
one() {
  for arm in before after; do
    COMPOISK_ARM=$arm "$RS" "$WT/dev/compoisk-cost2.R" "$2" "$3" "$4" > "$O/cost2-tmp-$1.txt" 2>&1
    grep "^COST" "$O/cost2-tmp-$1.txt" >> "$O/cost2-$1.txt" ||
      echo "COST $arm FAILED $2 $3 $4: $(tail -n 2 "$O/cost2-tmp-$1.txt" | tr '\n' ' ')" >> "$O/cost2-$1.txt"
  done
}
qa() {
  for f in com_poisson compois; do
    for form in plain cens re; do one a 20 $f $form; done
    one a lap150 $f plain
    one a obs500 $f re
  done
  echo "QUEUE A DONE $(date)"
}
qb() {
  for f in com_poisson compois; do
    for form in plain cens re; do one b 3000 $f $form; done
    one b obs1500 $f re
  done
  echo "QUEUE B DONE $(date)"
}
rm -f "$O/cost2-a.txt" "$O/cost2-b.txt"
echo "START $(date)"
qa &
qb &
wait
echo "COST DRIVER DONE $(date)"
