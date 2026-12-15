#!/usr/bin/env bash
# Lane r2cases, part 2, second pass: the references of c-po-sdup-poly7 and
# c-po-natfin-poly8 again (route B made global, `exhaustive`), with every
# other refs file and references.tsv row put back byte for byte; the 20
# draws of those two and of the five path cases renamed to DEFECT (their
# settled references say 0.89.1 fails them); each path that holds one of
# the seven, on and off; the switch-off table.
#   bash dev/r2cases-po-drive2.sh
# Run from the worktree root. Last line: "R2CASES PO DRIVE2 DONE ...".
set -u
LIB="C:/Users/adf44/source/r/rellib-r31"
LOG=dev/r2cases-po-refs-log
BK=dev/r2cases-po-refs-backup2
REF2=c-po-sdup-poly7,c-po-natfin-poly8
rm -rf "$BK"; cp -r dev/fitcorpus/data/refs "$BK"
cp dev/fitcorpus/data/references.tsv "$BK.references.tsv"
bash dev/fitcorpus/rscript.sh dev/fitcorpus/reference.R "$LIB" "$REF2" > "$LOG/ref-pass2.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/boundary.R "$LIB" "$REF2" > "$LOG/boundary-pass2.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/settle.R > "$LOG/settle-pass2.log" 2>&1
restored=0
for f in "$BK"/*; do
  b=$(basename "$f")
  case "$b" in c-po-sdup-poly7.*|c-po-natfin-poly8.*) continue ;; esac
  if ! cmp -s "$f" "dev/fitcorpus/data/refs/$b"; then
    cp "$f" "dev/fitcorpus/data/refs/$b"; restored=$((restored + 1))
  fi
done
N=dev/fitcorpus/data/references.tsv
awk -F'\t' 'NR==FNR{if(FNR>1 && $1!="c-po-sdup-poly7" && $1!="c-po-natfin-poly8")o[$1]=$0;next} FNR==1{print;next} ($1 in o){print o[$1];next} {print}' \
  "$BK.references.tsv" "$N" | tr -d '\r' > "$N.tmp" && mv "$N.tmp" "$N"
IDS=d-po-elfquad-crossed,d-po-elfsaw-ri,d-po-nlbasis-w1e6,d-po-prior-icpt,d-po-quadsd-sn,c-po-sdup-poly7,c-po-natfin-poly8
OUT=dev/r2cases-out/po-base2
mkdir -p "$OUT"
bash dev/fitcorpus/run-all.sh "$LIB" "$OUT" "$IDS" 1 > dev/r2cases-po-runall2.txt 2>&1
PO=dev/r2cases-out/pathoff
A=quad_sd_up_escape,prior_conflict_escape,natural_finish
B=nl_basis_descent,elf_quad_attempt,elf_sawtooth_mark,sd_up_escape
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" "$A" "$PO" > "$PO/a2.log" 2>&1 &
p1=$!
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" "$B" "$PO" > "$PO/b2.log" 2>&1
wait $p1
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" table "$PO" > "$PO/table2.log" 2>&1
echo "R2CASES PO DRIVE2 DONE refs: $(grep -c '| SETTLED |' "$LOG/ref-pass2.log") of 2 settled by reference.R; old files restored: $restored; $(tail -n 1 dev/r2cases-po-runall2.txt); $(tail -n 1 "$PO/a2.log"); $(tail -n 1 "$PO/b2.log"); $(tail -n 1 "$PO/table2.log")"
