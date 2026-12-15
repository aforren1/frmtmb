#!/usr/bin/env bash
# Lane r2cases: recompute the references of the named new cases (one
# process), then boundary.R and settle.R, and put back every pre-existing
# meta file and references.tsv row from the backup of dev/r2cases-refs.sh:
# settle.R rewrites every case's meta file, and on 27 old cases it moved
# the diagnostic columns se_ai and se_bi by up to 2e-8 relative (no
# decision column), which this lane must not change.
#   bash dev/r2cases-refs2.sh <ids, comma-separated>
set -u
LIB="C:/Users/adf44/source/r/rellib-r31"
IDS="$1"
LOG=dev/r2cases-refs-log
BK=dev/r2cases-refs-backup
bash dev/fitcorpus/rscript.sh dev/fitcorpus/reference.R "$LIB" "$IDS" > "$LOG/ref2.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/boundary.R "$LIB" "$IDS" > "$LOG/boundary2.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/settle.R > "$LOG/settle2.log" 2>&1
restored=0
for f in "$BK"/*; do
  b=$(basename "$f")
  if ! cmp -s "$f" "dev/fitcorpus/data/refs/$b"; then
    cp "$f" "dev/fitcorpus/data/refs/$b"; restored=$((restored + 1))
  fi
done
N=dev/fitcorpus/data/references.tsv
awk -F'\t' 'NR==FNR{if(FNR>1)o[$1]=$0;next} FNR==1{print;next} ($1 in o){print o[$1];next} {print}' \
  "$BK.references.tsv" "$N" | tr -d '\r' > "$N.tmp" && mv "$N.tmp" "$N"
echo "R2CASES REFS2 DONE $(grep -c '| SETTLED |' "$LOG/ref2.log") settled by reference.R; old files restored: $restored"
