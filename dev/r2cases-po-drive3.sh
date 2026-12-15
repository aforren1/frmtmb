#!/usr/bin/env bash
# Lane r2cases, part 2, third pass: c-po-nlbasis-w1e6, c-po-prior-icpt,
# c-po-sdup-poly7 and c-po-natfin-poly8 scored on value only (se_scored =
# FALSE; the first two are CONTROLs again: their reference SEs are lost
# by the flat test's raw-diagonal cut, not by frmtmb). Their references
# again, with every other refs file and references.tsv row put back byte
# for byte; their 20 draws; the four paths that hold them, on and off; the
# switch-off table; then the read-only count of reference SEs lost by
# scale alone (dev/r2cases-selost.R).
#   bash dev/r2cases-po-drive3.sh
# Run from the worktree root. Last line: "R2CASES PO DRIVE3 DONE ...".
set -u
LIB="C:/Users/adf44/source/r/rellib-r31"
LOG=dev/r2cases-po-refs-log
BK=dev/r2cases-po-refs-backup3
REF3=c-po-nlbasis-w1e6,c-po-prior-icpt,c-po-sdup-poly7,c-po-natfin-poly8
rm -rf "${BK:?}"; cp -r dev/fitcorpus/data/refs "$BK"
cp dev/fitcorpus/data/references.tsv "$BK.references.tsv"
bash dev/fitcorpus/rscript.sh dev/fitcorpus/reference.R "$LIB" "$REF3" > "$LOG/ref-pass3.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/boundary.R "$LIB" "$REF3" > "$LOG/boundary-pass3.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/fitcorpus/settle.R > "$LOG/settle-pass3.log" 2>&1
restored=0
for f in "$BK"/*; do
  b=$(basename "$f")
  case "$b" in c-po-nlbasis-w1e6.*|c-po-prior-icpt.*|c-po-sdup-poly7.*|c-po-natfin-poly8.*) continue ;; esac
  if ! cmp -s "$f" "dev/fitcorpus/data/refs/$b"; then
    cp "$f" "dev/fitcorpus/data/refs/$b"; restored=$((restored + 1))
  fi
done
N=dev/fitcorpus/data/references.tsv
awk -F'\t' 'NR==FNR{if(FNR>1 && $1!="c-po-nlbasis-w1e6" && $1!="c-po-prior-icpt" && $1!="c-po-sdup-poly7" && $1!="c-po-natfin-poly8")o[$1]=$0;next} FNR==1{print;next} ($1 in o){print o[$1];next} {print}' \
  "$BK.references.tsv" "$N" | tr -d '\r' > "$N.tmp" && mv "$N.tmp" "$N"
OUT=dev/r2cases-out/po-base3
mkdir -p "$OUT"
bash dev/fitcorpus/run-all.sh "$LIB" "$OUT" "$REF3" 1 > dev/r2cases-po-runall3.txt 2>&1
PO=dev/r2cases-out/pathoff
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" nl_basis_descent,prior_conflict_escape,sd_up_escape,natural_finish "$PO" > "$PO/c3.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/r2cases-pathoff.R "$LIB" table "$PO" > "$PO/table3.log" 2>&1
bash dev/fitcorpus/rscript.sh dev/r2cases-selost.R "$LIB" dev/r2cases-out/selost.tsv > dev/r2cases-selost.log 2>&1
echo "R2CASES PO DRIVE3 DONE refs: $(grep -c '| SETTLED |' "$LOG/ref-pass3.log") of 4 settled by reference.R; old files restored: $restored; $(tail -n 1 dev/r2cases-po-runall3.txt); $(tail -n 1 "$PO/c3.log"); $(tail -n 1 "$PO/table3.log"); $(tail -n 1 dev/r2cases-selost.log)"
