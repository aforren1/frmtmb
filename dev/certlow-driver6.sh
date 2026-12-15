#!/usr/bin/env bash
# Lane certlow, sixth driver (re-review punch list: the exact alias source,
# the innermost collector, the rebuilt scratch merge), on the lane build:
#   P. the alias probe dev/certlow-p8.R on the reference BLAS;
#   M. the scratch merge (certlow + runoff + olre, dev/certlow-merge-pkg,
#      installed in dev/certlow-merge-lib): nine files, one per process;
#   A. the audit of every flat-loss file (dev/certlow-audit-files.txt) plus
#      test-conditions.R and test-registry-helper.R, under the tracer, into
#      dev/certlow-audit6, its summary, and its comparison with driver 5's
#      dev/certlow-audit (the files whose returned levels changed);
#   B. under OpenBLAS 0.3.26 and 0.3.32 (R copies rebuilt): the seven named
#      files, every audit file whose level changed, and the alias probe;
#   C. the corpus [JOIN] sample, scored against rellib-r31 and the item-6
#      build;
#   D. a fresh roxygen run of frmtmb and frmtmb.spatial against man/ and
#      NAMESPACE; dev/ciharden-out removed.
# Two R processes at a time. Log: dev/certlow-driver6.log. Last line:
# "CERTLOW-DRIVER6 DONE <time>".
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-certlow
: "${TMP:?TMP is unset}"
stage() { echo "== $* $(date +%T)"; }
MYLIB=C:/Users/adf44/source/r/wt-certlow-lib
BASE=C:/Users/adf44/source/r/rellib-r31
res() {
  for t in "$@"; do
    echo "$(basename "$t" .txt): $(grep -a "^RESULT" "$t" | tail -1)"
    grep -a "^DETAIL" "$t" | grep -v "DETAIL SKIP" | cut -c1-300
  done
}

stage "P: alias probe, reference BLAS"
bash dev/fitcorpus/rscript.sh dev/certlow-p8.R lane > dev/certlow-p8-ref6.log 2>&1
grep -a "^seed" dev/certlow-p8-ref6.log | cut -c1-80
tail -n 1 dev/certlow-p8-ref6.log

stage "M: scratch merge, nine files"
mkdir -p dev/certlow-m6; rm -f dev/certlow-m6/*.txt
for f in test-cert-flat.R test-cert.R test-se-limit.R test-ordbeta.R \
         test-ordinal-disc-thres.R test-registry-helper.R test-fit-restart.R \
         test-conditions.R test-weights-unbounded.R; do
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
  ( bash dev/certlow-merge-one.sh "$f" > "dev/certlow-m6/$(basename "$f" .R).txt" 2>&1 ) &
done
wait
res dev/certlow-m6/*.txt

stage "A: audit, reference BLAS"
export CERTLOW_AUDIT_DIR=C:/Users/adf44/source/r/frmtmb-wt-certlow/dev/certlow-audit6
rm -rf dev/certlow-audit6 dev/certlow-a7; mkdir -p dev/certlow-audit6 dev/certlow-a7
JL=dev/certlow-a7-jobs.txt; : > "$JL"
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
  ( bash dev/certlow-audit-one.sh after "$p" "$f" < /dev/null > "dev/certlow-a7/$p--$(basename "$f" .R).txt" 2>&1 ) &
done < "$JL"
wait
unset CERTLOW_AUDIT_DIR
echo "files: $(wc -l < "$JL")"
for t in dev/certlow-a7/*.txt; do
  r=$(grep -a "^RESULT" "$t" | tail -1)
  [ -n "$r" ] || r="NO RESULT LINE"
  case "$r" in *"fail=0 err=0 skip=0 warn=0"*) ;; *) echo "$(basename "$t" .txt): $r";; esac
  grep -a "^DETAIL" "$t" | grep -v "DETAIL SKIP" | cut -c1-300
done
echo "RESULT lines: $(grep -al "^RESULT" dev/certlow-a7/*.txt | wc -l); passes: $(cat dev/certlow-a7/*.txt | grep -a "^RESULT" | sed 's/.*pass=\([0-9]*\).*/\1/' | awk '{s+=$1} END {print s}')"
for f in cert-flat cert se-check se-limit fit-restart conditions registry-helper; do
  echo "frmtmb--test-$f: $(grep -a "^RESULT" "dev/certlow-a7/frmtmb--test-$f.txt" | tail -1)"
done
bash dev/fitcorpus/rscript.sh dev/certlow-audit-sum.R dev/certlow-audit6 > dev/certlow-audit-sum6.log 2>&1
tail -n 1 dev/certlow-audit-sum6.log
bash dev/fitcorpus/rscript.sh dev/certlow-audit-cmp.R dev/certlow-audit dev/certlow-audit6 > dev/certlow-audit-cmp6.log 2>&1
grep -a "^CHANGED\|^CMP" dev/certlow-audit-cmp6.log

stage "B: OpenBLAS copies of R"
for v in 0.3.26 0.3.32; do
  [ -x "dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe" ] ||
    bash dev/ciharden-openblas.sh "$v" lapack > "dev/certlow-rob-build-$v.log" 2>&1 ||
    echo "OPENBLAS $v BUILD FAILED: $(tail -3 "dev/certlow-rob-build-$v.log")"
done
stage "B: named and changed files, and the alias probe, under OpenBLAS 0.3.26 and 0.3.32"
mkdir -p dev/certlow-t6; rm -f dev/certlow-t6/*.txt
OBL=dev/certlow-t6-files.txt; : > "$OBL"
for f in cert-flat cert se-check se-limit fit-restart conditions registry-helper; do
  echo "frmtmb tests/testthat/test-$f.R" >> "$OBL"
done
grep -a "^CHANGED" dev/certlow-audit-cmp6.log | while read -r _ p f; do
  if [ "$p" = frmtmb ]; then g="tests/testthat/$f"; else g="extensions/$p/tests/testthat/$f"; fi
  grep -q " $g\$" "$OBL" || echo "$p $g" >> "$OBL"
done
cat "$OBL"
while read -r p f; do
  ( bash dev/certlow-one-ob.sh 0.3.26 "$p" "$f" < /dev/null > "dev/certlow-t6/ob26--$p--$(basename "$f" .R).txt" 2>&1 ) &
  ( bash dev/certlow-one-ob.sh 0.3.32 "$p" "$f" < /dev/null > "dev/certlow-t6/ob32--$p--$(basename "$f" .R).txt" 2>&1 ) &
  wait
done < "$OBL"
res dev/certlow-t6/*.txt
for v in 0.3.26 0.3.32; do
  "dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe" dev/certlow-p8.R lane > "dev/certlow-p8-ob$v.log" 2>&1 &
done
wait
for v in 0.3.26 0.3.32; do
  echo "p8 OpenBLAS $v:"
  grep -a "^seed" "dev/certlow-p8-ob$v.log" | cut -c1-80
  tail -n 1 "dev/certlow-p8-ob$v.log"
done

stage "C: corpus [JOIN] sample on this build"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
DEF=$(paste -sd, dev/certlow-join-defect.txt)
CON=$(paste -sd, dev/certlow-join-control.txt)
O=dev/certlow-join-fix6; rm -rf "$O"
CERTLOW_SE_TRACE=1 FC_MAX_DRAWS=5 bash dev/certlow-corpus/run-all.sh "$MYLIB;$BASE" "$O" "$DEF"
CERTLOW_SE_TRACE=1 FC_MAX_DRAWS=1 bash dev/certlow-corpus/run-all.sh "$MYLIB;$BASE" "$O" "$CON"
bash dev/fitcorpus/rscript.sh dev/certlow-score.R dev/certlow-join-before \
  "$O" dev/certlow-sar-before dev/certlow-sar-after > dev/certlow-score-fix6.log 2>&1
bash dev/fitcorpus/rscript.sh dev/certlow-score.R dev/certlow-join-after6 \
  "$O" dev/certlow-sar-before dev/certlow-sar-after > dev/certlow-score-fix66.log 2>&1
bash dev/fitcorpus/rscript.sh dev/certlow-score.R dev/certlow-join-fix5 \
  "$O" dev/certlow-sar-before dev/certlow-sar-after > dev/certlow-score-fix56b.log 2>&1
grep -a "controls warned\|draws worse\|SCORE DONE\|missing" dev/certlow-score-fix6.log dev/certlow-score-fix66.log dev/certlow-score-fix56b.log

stage "D: roxygen against man/ and NAMESPACE"
sum_man() { (cd "$1" && md5sum NAMESPACE man/*.Rd); }
sum_man . > "$TMP/certlow-man-before.txt"
sum_man extensions/frmtmb.spatial > "$TMP/certlow-spman-before.txt"
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/certlow-roxy.R > dev/certlow-roxy6.log 2>&1
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/certlow-roxy.R extensions/frmtmb.spatial >> dev/certlow-roxy6.log 2>&1
sum_man . | diff "$TMP/certlow-man-before.txt" - && echo "ROXY frmtmb: man/ and NAMESPACE unchanged"
sum_man extensions/frmtmb.spatial | diff "$TMP/certlow-spman-before.txt" - && echo "ROXY frmtmb.spatial: man/ and NAMESPACE unchanged"
grep -a "^Writing\|^✖" dev/certlow-roxy6.log
rm -rf dev/ciharden-out && echo "dev/ciharden-out removed"

echo "CERTLOW-DRIVER6 DONE $(date +%T)"
