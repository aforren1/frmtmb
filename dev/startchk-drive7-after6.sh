#!/usr/bin/env bash
# Lane startchk: start drive7 once drive6 is done (two R processes at most).
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
until grep -q "STARTCHK DRIVE6 DONE" dev/startchk-out/drive6.log; do sleep 30; done
bash dev/startchk-drive7.sh > dev/startchk-out/drive7.log 2>&1
