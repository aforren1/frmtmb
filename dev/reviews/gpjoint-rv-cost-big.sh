#!/bin/bash
# Reviewer of lane gpjoint: cost at n 500 and 1000 (2 exact terms), with a
# watchdog that stops this script's own R process above 3.8 GB.
cd /c/Users/adf44/source/r/frmtmb-wt-gpjoint || exit 1
O=dev/reviews/gpjoint-rv-out
for cfg in "500 2 2" "1000 2 1"; do
  set -- $cfg
  bash dev/gpjoint-run.sh $O/cost-$1-$2.log dev/reviews/gpjoint-rv-cost.R $1 $2 $3 &
  rp=$!
  while kill -0 $rp 2>/dev/null; do
    ws=$(powershell -NoProfile -Command "(Get-CimInstance Win32_Process | Where-Object { \$_.CommandLine -like '*gpjoint-rv-cost.R $1 $2*' -and \$_.Name -like 'R*.exe' } | ForEach-Object { (Get-Process -Id \$_.ProcessId).WorkingSet64 } | Measure-Object -Maximum).Maximum")
    ws=${ws:-0}; ws=${ws%%.*}
    if [ "$ws" -gt 3800000000 ] 2>/dev/null; then
      echo "WATCHDOG $1 $2 ws $ws: stopping" >> $O/cost-$1-$2.log
      powershell -NoProfile -Command "Get-CimInstance Win32_Process | Where-Object { \$_.CommandLine -like '*gpjoint-rv-cost.R $1 $2*' } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force }"
      break
    fi
    echo "$(date +%H:%M:%S) n $1 ws $ws" >> $O/cost-big-mem.log
    sleep 20
  done
  wait $rp
done
echo "COSTBIG DONE $(date +%H:%M:%S)"
