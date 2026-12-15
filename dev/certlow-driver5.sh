#!/usr/bin/env bash
# Lane certlow, fifth driver (after the check ERROR fix and the gp white-limit direction test): on the lane build,
#   A. the B1 audit: every test file of the 505-event flat-loss count
#      (dev/certlow-audit-files.txt) and test-conditions.R, one file per
#      process, under the audit tracer, then its summary;
#   B. the files with changed assertions under OpenBLAS 0.3.26 and 0.3.32
#      (the R copies are rebuilt first: dev/ciharden-out was removed);
#   C. the corpus [JOIN] sample on this build, scored against rellib-r31
#      and against the item-6 build;
#   D. R CMD check --as-cran of frmtmb and frmtmb.spatial.
# Two R processes at a time. Log: dev/certlow-driver5.log. Last line:
# "CERTLOW-DRIVER5 DONE <time>".
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-certlow
: "${TMP:?TMP is unset}"
stage() { echo "== $* $(date +%T)"; }
MYLIB=C:/Users/adf44/source/r/wt-certlow-lib
BASE=C:/Users/adf44/source/r/rellib-r31

stage "P: probes on the final build (B1 p6, ray p6, M2 p1b, M3 p1c, item 4 p4, item 1 p1 and body)"
P=(
  "dev/certlow-b1.R lane:dev/certlow-b1-final5.log"
  "dev/certlow-p6.R after:dev/certlow-p6-final5.log"
  "dev/certlow-m-p1b.R lane:dev/certlow-m-p1b-final5.log"
  "dev/certlow-m-p1c.R lane:dev/certlow-m-p1c-final5.log"
  "dev/certlow-m-p4.R lane:dev/certlow-m-p4-final5.log"
  "dev/certlow-p1.R after:dev/certlow-p1-final5.log"
  "dev/certlow-b1-body.R after:dev/certlow-b1-body-final5.log"
)
for j in "${P[@]}"; do
  cmd=${j%%:*}; log=${j#*:}
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
  ( bash dev/fitcorpus/rscript.sh $cmd > "$log" 2>&1 ) &
done
wait
for j in "${P[@]}"; do log=${j#*:}; echo "$log: $(tail -n 1 "$log")"; done

stage "A: audit, reference BLAS"
rm -rf dev/certlow-audit dev/certlow-a6; mkdir -p dev/certlow-audit dev/certlow-a6
JL=dev/certlow-a6-jobs.txt; : > "$JL"
while read -r n pf; do
  p=${pf%%--*}; f=${pf#*--}
  if [ "$p" = frmtmb ]; then echo "$p tests/testthat/$f" >> "$JL"
  else echo "$p extensions/$p/tests/testthat/$f" >> "$JL"; fi
done < dev/certlow-audit-files.txt
echo "frmtmb tests/testthat/test-conditions.R" >> "$JL"
echo "frmtmb tests/testthat/test-registry-helper.R" >> "$JL"
while read -r p f; do
  [ -f "$f" ] || { echo "MISSING $f"; continue; }
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
  ( bash dev/certlow-audit-one.sh after "$p" "$f" > "dev/certlow-a6/$p--$(basename "$f" .R).txt" 2>&1 ) &
done < "$JL"
wait
echo "files: $(wc -l < "$JL")"
for t in dev/certlow-a6/*.txt; do
  r=$(grep -a "^RESULT" "$t" | tail -1)
  [ -n "$r" ] || r="NO RESULT LINE"
  case "$r" in *"fail=0 err=0 skip=0 warn=0"*) ;; *) echo "$(basename "$t" .txt): $r";; esac
  grep -a "^DETAIL" "$t" | grep -v "DETAIL SKIP" | cut -c1-300
done
echo "RESULT lines: $(grep -al "^RESULT" dev/certlow-a6/*.txt | wc -l); passes: $(cat dev/certlow-a6/*.txt | grep -a "^RESULT" | sed 's/.*pass=\([0-9]*\).*/\1/' | awk '{s+=$1} END {print s}')"
bash dev/fitcorpus/rscript.sh dev/certlow-audit-sum.R dev/certlow-audit > dev/certlow-audit-sum5.log 2>&1
tail -n 1 dev/certlow-audit-sum5.log

stage "B: OpenBLAS copies of R"
for v in 0.3.26 0.3.32; do
  [ -x "dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe" ] ||
    bash dev/ciharden-openblas.sh "$v" lapack > "dev/certlow-rob-build-$v.log" 2>&1 ||
    echo "OPENBLAS $v BUILD FAILED: $(tail -3 "dev/certlow-rob-build-$v.log")"
done
stage "B: changed assertions under OpenBLAS 0.3.26 and 0.3.32"
mkdir -p dev/certlow-t5; rm -f dev/certlow-t5/*.txt
for f in tests/testthat/test-cert-flat.R tests/testthat/test-cert.R \
         tests/testthat/test-conditions.R tests/testthat/test-fit-restart.R \
         tests/testthat/test-se-limit.R tests/testthat/test-registry-helper.R \
         tests/testthat/test-gp-kernels.R; do
  ( bash dev/certlow-one-ob.sh 0.3.26 frmtmb "$f" > "dev/certlow-t5/ob26--$(basename "$f" .R).txt" 2>&1 ) &
  ( bash dev/certlow-one-ob.sh 0.3.32 frmtmb "$f" > "dev/certlow-t5/ob32--$(basename "$f" .R).txt" 2>&1 ) &
  wait
done
for t in dev/certlow-t5/*.txt; do
  echo "$(basename "$t" .txt): $(grep -a "^RESULT" "$t" | tail -1)"
  grep -a "^DETAIL" "$t" | cut -c1-300
done

stage "C: corpus [JOIN] sample on this build"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
DEF=$(paste -sd, dev/certlow-join-defect.txt)
CON=$(paste -sd, dev/certlow-join-control.txt)
O=dev/certlow-join-fix5; rm -rf "$O"
CERTLOW_SE_TRACE=1 FC_MAX_DRAWS=5 bash dev/certlow-corpus/run-all.sh "$MYLIB;$BASE" "$O" "$DEF"
CERTLOW_SE_TRACE=1 FC_MAX_DRAWS=1 bash dev/certlow-corpus/run-all.sh "$MYLIB;$BASE" "$O" "$CON"
bash dev/fitcorpus/rscript.sh dev/certlow-score.R dev/certlow-join-before \
  "$O" dev/certlow-sar-before dev/certlow-sar-after > dev/certlow-score-fix5.log 2>&1
bash dev/fitcorpus/rscript.sh dev/certlow-score.R dev/certlow-join-after6 \
  "$O" dev/certlow-sar-before dev/certlow-sar-after > dev/certlow-score-fix56.log 2>&1
grep -a "controls warned\|draws worse\|SCORE DONE\|missing" dev/certlow-score-fix5.log dev/certlow-score-fix56.log
echo "corpus fits with a flat SE loss (tracer lines per case):"
grep -c "^SELOST_FLAT" "$O"/logs/*.log | grep -v ":0$" || true

stage "D: R CMD check --as-cran"
bash dev/certlow-check.sh frmtmb frmtmb.spatial

echo "CERTLOW-DRIVER5 DONE $(date +%T)"
