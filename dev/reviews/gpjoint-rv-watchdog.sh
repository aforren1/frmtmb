#!/bin/bash
# Reviewer of lane gpjoint: stop this reviewer's own cost R processes
# (command line holds gpjoint-rv-cost.R) above 3.8 GB; ends with the driver.
O=/c/Users/adf44/source/r/frmtmb-wt-gpjoint/dev/reviews/gpjoint-rv-out
while kill -0 2062689 2>/dev/null; do
  ws=$(powershell -NoProfile -Command "(Get-CimInstance Win32_Process | Where-Object { \$_.CommandLine -like '*gpjoint-rv-cost.R*' } | ForEach-Object { (Get-Process -Id \$_.ProcessId -ErrorAction SilentlyContinue).WorkingSet64 } | Measure-Object -Maximum).Maximum")
  ws=${ws:-0}; ws=${ws%%.*}
  echo "$(date +%H:%M:%S) ws $ws" >> $O/watchdog.log
  if [ "$ws" -gt 3800000000 ] 2>/dev/null; then
    echo "WATCHDOG stopping at ws $ws" >> $O/watchdog.log
    powershell -NoProfile -Command "Get-CimInstance Win32_Process | Where-Object { \$_.CommandLine -like '*gpjoint-rv-cost.R*' } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force }"
  fi
  sleep 15
done
