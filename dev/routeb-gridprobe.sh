#!/usr/bin/env bash
# Lane routeb: dev/routeb-grid.R's probe mode on the grid fits the lane
# changed (gridcmp-*-m1.txt), r28 and lib at once.
cd /c/Users/adf44/source/r/frmtmb-wt-routeb || exit 1
L=dev/routeb-log
for spec in "calib|gau|^calib gau binlev (1 NA 1 5|1 NA x 4|10 NA (1 5|x 4|x 5)|100 NA (1 5|x 4|x 5))$" \
            "calib2|gau|^calib2 gau binlev ((0.5|1|2) NA (1 5|x 4|x 8)|3 NA (1 5|x 4))$" \
            "sweep|gau|^sweep cauchy (3|7|8|14|19|20)$"; do
  IFS='|' read -r g fam rx <<< "$spec"
  rx="${spec#*|*|}"
  for arm in r28 lib; do
    bash dev/routeb-r.sh $L/gridprobe-$g-$arm.log dev/routeb-grid.R $arm none $g $fam "$rx" &
  done
  wait
done
echo GRIDPROBE DONE
