#!/usr/bin/env bash
# Lane cumse, fix round 2: every pair of the equivalence survey measured on
# the lane build, one pair at a time (a pair uses two R processes), with
# the axis-rule counter of dev/cumse-r2hook.R, into dev/cumse-equiv-out/.
# Then dev/cumse-equiv-cmp.R compares each pair with the record.
#   bash dev/cumse-equiv.sh
cd C:/Users/adf44/source/r/frmtmb-wt-cumse
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export FRMTMB_EQUIV_LIB="C:/Users/adf44/source/r/wt-cumse-lib;C:/Users/adf44/source/r/rellib-r23"
export R_PROFILE_USER=C:/Users/adf44/source/r/frmtmb-wt-cumse/dev/cumse-r2hook.R
export R_PARALLEL_PORT=11857
OUT=dev/cumse-equiv-out
mkdir -p "$OUT/logs"
ids=$(cut -f1 dev/equiv-data/results.tsv | tr -d '"' | tail -n +2)
for id in $ids; do
  "$RS" dev/equiv-measure.R "$id" "$OUT" > "$OUT/logs/$id.txt" 2>&1
done
"$RS" dev/cumse-equiv-cmp.R "$OUT"
