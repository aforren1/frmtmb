#!/usr/bin/env bash
# Review of the flat fix: cost runs, two R processes at a time.
#  1. timing3.R on the 151 controls (two lanes);
#  2. xlib.R on the 151 controls, rellib-r29 and rellib-r30 side by side
#     (one case at a time, both libraries at once, so load is shared).
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/rel089-flatfix/review/out
IDS=dev/rel089-flatfix/out/timing-ids.txt
mkdir -p $O/timing3 $O/timing3-log $O/xlib $O/xlib-log
echo "== timing3 $(date +%T)"
tl() {
  awk -v p="$1" 'NR % 2 == p' $IDS | while read -r id; do
    timeout 1800 "$R" dev/rel089-flatfix/review/timing3.R "$id" $O/timing3 \
      > "$O/timing3-log/$id.log" 2>&1
    echo "t$1 $id rc=$?"
  done
}
tl 0 &
pa=$!
tl 1 &
pb=$!
wait $pa $pb
echo "timing3 files: $(ls $O/timing3/*.tsv | wc -l)"
echo "== xlib $(date +%T)"
while read -r id; do
  timeout 1800 "$R" dev/rel089-flatfix/review/xlib.R C:/Users/adf44/source/r/rellib-r29 "$id" $O/xlib > "$O/xlib-log/$id--r29.log" 2>&1 &
  p1=$!
  timeout 1800 "$R" dev/rel089-flatfix/review/xlib.R C:/Users/adf44/source/r/rellib-r30 "$id" $O/xlib > "$O/xlib-log/$id--r30.log" 2>&1 &
  p2=$!
  wait $p1 $p2
  echo "x $id"
done < $IDS
echo "xlib files: $(ls $O/xlib/*.tsv | wc -l)"
echo "REVIEW COST DRIVER DONE $(date '+%F %T')"
