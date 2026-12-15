#!/usr/bin/env bash
# The lane's after-arm probes, two R processes at a time.
cd C:/Users/adf44/source/r/frmtmb-wt-certlow
R=dev/fitcorpus/rscript.sh
( bash $R dev/certlow-p1.R after 20 > dev/certlow-p1-after.log 2>&1
  bash $R dev/certlow-p6.R after > dev/certlow-p6-after.log 2>&1
  bash $R dev/certlow-p8.R after > dev/certlow-p8-after.log 2>&1 ) &
( bash $R dev/certlow-p2c.R after > dev/certlow-p2c-after.log 2>&1
  bash $R dev/certlow-p3.R after > dev/certlow-p3-after.log 2>&1
  bash $R dev/certlow-p4.R after > dev/certlow-p4-after.log 2>&1
  bash $R dev/certlow-p10.R after > dev/certlow-p10-after.log 2>&1
  bash $R dev/certlow-p7.R after > dev/certlow-p7-after.log 2>&1 ) &
wait
echo PROBES-AFTER-DONE
