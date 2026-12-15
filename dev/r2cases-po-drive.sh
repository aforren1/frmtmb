#!/usr/bin/env bash
# Lane r2cases, part 2: references of the path cases (reference.R in two
# processes, boundary.R, rerun-indep.R, settle.R; every file and
# references.tsv row that existed before is put back byte for byte, since
# settle.R rewrites every meta file), the 20 ulp draws with every path on
# (run-all.sh, traced as the baseline is), then each path on and off
# (dev/r2cases-pathoff.R, two processes) and the switch-off table.
#   bash dev/r2cases-po-drive.sh
# Run from the worktree root. Last line: "R2CASES PO DRIVE DONE ...".
set -u
LIB="C:/Users/adf44/source/r/rellib-r31"
IDS=$(cat dev/r2cases-po-ids.txt)
LOG=dev/r2cases-po-refs-log
mkdir -p "$LOG"
BK=dev/r2cases-po-refs-backup
rm -rf "$BK"; cp -r dev/fitcorpus/data/refs "$BK"
cp dev/fitcorpus/data/references.tsv "$BK.references.tsv"
IFS=',' read -r -a arr <<< "$IDS"
bash dev/fitcorpus/ref-all.sh "$LIB" "$LOG" "${arr[@]}" > "$LOG/ref-all.txt" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/boundary.R "$LIB" "$IDS" > "$LOG/boundary.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/rerun-indep.R "$LIB" "$IDS" > "$LOG/rerun-indep.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/settle.R > "$LOG/settle.log" 2>&1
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
echo "refs: $(tail -n 1 "$LOG/ref-all.txt"); old files restored: $restored" > "$LOG/summary.txt"
OUT=dev/r2cases-out/po-base
mkdir -p "$OUT"
bash dev/fitcorpus/run-all.sh "$LIB" "$OUT" "$IDS" 1 > dev/r2cases-po-runall.txt 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/summarize.R "$OUT" > "$OUT/summarize.log" 2>&1
PO=dev/r2cases-out/pathoff
mkdir -p "$PO"
A=nl_basis_descent,fit_recovery_starts,mixture_starts,elf_quad_attempt,escape_stationary,frechet_ridge_gain,gev_xi_slope,mo_search,nonfinite_not_converged
B=optimizer_from_best,quad_sd_up_escape,elf_sawtooth_mark,elf_scan_late,open_end_rescue,prior_conflict_escape,nl_fit_off_saddle,sd_up_escape,natural_finish
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" "$A" "$PO" > "$PO/a.log" 2>&1 &
p1=$!
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" "$B" "$PO" > "$PO/b.log" 2>&1
wait $p1
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" table "$PO" > "$PO/table.log" 2>&1
echo "R2CASES PO DRIVE DONE $(cat "$LOG/summary.txt"); $(tail -n 1 dev/r2cases-po-runall.txt); $(tail -n 1 "$PO/a.log"); $(tail -n 1 "$PO/b.log"); $(tail -n 1 "$PO/table.log")"
