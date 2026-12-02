#!/usr/bin/env bash
# Release review of 0.86.0: one R process at a time, parts of probe.R.
cd /c/Users/adf44/source/r/frmtmb-wt-rel086 || exit 1
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/reviews/rel086-rv
R25=C:/Users/adf44/source/r/rellib-r25
R24=C:/Users/adf44/source/r/rellib-r24
run() {  # part lib tag
  "$RS" $O/probe.R "$1" "$2" > "$O/probe-$1-$3.txt" 2>&1
  echo "$(date +%T) part $1 $3 exit $?" >> $O/drive.txt
}
: > $O/drive.txt
run A $R25 r25
run B $R25 r25
run C $R25 r25
run C $R24 r24
run E $R25 r25
run D $R25 r25
echo "DRIVE END $(date '+%F %T')" >> $O/drive.txt
