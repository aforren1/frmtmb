#!/usr/bin/env bash
# Lane r2cases: the references of the new cases on rellib-r31 (reference.R
# in two processes, then boundary.R, rerun-indep.R and settle.R), with a
# byte check that settle.R left every existing reference as it was.
#   bash dev/r2cases-refs.sh <ids, comma-separated>
# Run from the worktree root. Last line: "R2CASES REFS DONE ...".
set -u
LIB="C:/Users/adf44/source/r/rellib-r31"
IDS="$1"
LOG=dev/r2cases-refs-log
mkdir -p "$LOG"
BK=dev/r2cases-refs-backup
rm -rf "$BK"; cp -r dev/fitcorpus/data/refs "$BK"
cp dev/fitcorpus/data/references.tsv "$BK.references.tsv"
IFS=',' read -r -a arr <<< "$IDS"
bash dev/fitcorpus/ref-all.sh "$LIB" "$LOG" "${arr[@]}" > "$LOG/ref-all.txt" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/boundary.R "$LIB" "$IDS" > "$LOG/boundary.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/rerun-indep.R "$LIB" "$IDS" > "$LOG/rerun-indep.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/settle.R > "$LOG/settle.log" 2>&1
# every file that existed before must be byte-identical after settle.R
changed=0
for f in "$BK"/*; do
  b=$(basename "$f")
  if ! cmp -s "$f" "dev/fitcorpus/data/refs/$b"; then
    echo "CHANGED $b" >> "$LOG/changed.txt"; changed=$((changed + 1))
  fi
done
echo "R2CASES REFS DONE $(tail -n 1 "$LOG/ref-all.txt"); existing ref files changed: $changed"
