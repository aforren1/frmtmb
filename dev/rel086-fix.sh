#!/usr/bin/env bash
# The fix round after the release review of 0.86.0
# (dev/reviews/2026-12-02-rel086.md, FIX), one R process at a time but
# for the tiers, which run 2:
#   1. the new M1 test (test-gp-exact-white.R) on rellib-r25 as it is
#      (before the fix) and on rellib-r24;
#   2. roxygen of core, install of core into rellib-r25 (no extension
#      changed);
#   3. the review's files (dev/rel086-log/fix.jobs, 23, built from the
#      tree's directory) plain and gated, one file per process;
#   4. the same files under OpenBLAS 0.3.26 and 0.3.32 with LAPACK,
#      CORETYPE unset and Haswell; the copies deleted after;
#   5. the docs check (roxygen again, installed code against the tree,
#      check_pkgdown(), build-docs).
# Final line "FIX DRIVER END <date>".
#   nohup bash dev/rel086-fix.sh > dev/rel086-log/fix.txt 2>&1 &
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel086/dev/rel086-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel086 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
L=dev/rel086-log
R25=C:/Users/adf44/source/r/rellib-r25
R24=C:/Users/adf44/source/r/rellib-r24
sumline() { echo "$1: $(tail -1 dev/ciharden-log/$1.sum) | $(awk '/RESULT/' dev/ciharden-log/$1.sum | awk '{for(i=1;i<=NF;i++) if ($i ~ /^(pass|fail|err|skip|warn)=/) {split($i,a,"="); t[a[1]]+=a[2]}} END {printf "pass %d fail %d err %d skip %d warn %d", t["pass"], t["fail"], t["err"], t["skip"], t["warn"]}') | lib: $(grep -h '^lib:' dev/ciharden-log/$1-suite/*.txt | grep -o 'rellib-r2[0-9]' | sort | uniq -c | tr '\n' ' ')"; grep RESULT dev/ciharden-log/$1.sum | grep -vE 'fail=0 err=0 skip=[0-9]+ warn=0' || true; }
echo "== 1 new test before the fix $(date +%T)"
ROUND_BASE=$R25 bash dev/ciharden-scan.sh r086-fix-pre ref base 1 $L/fix-new.jobs > /dev/null 2>&1
sumline r086-fix-pre
ROUND_BASE=$R24 bash dev/ciharden-scan.sh r086-fix-r24 ref base 1 $L/fix-new.jobs > /dev/null 2>&1
sumline r086-fix-r24
echo "== 2 roxygen and install $(date +%T)"
export REL086_LIB=$R25
"/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/rel086-rox.R frmtmb > $L/fix-rox.txt 2>&1
echo "rox: $(tail -1 $L/fix-rox.txt)"
bash dev/rel086-install.sh $R25 core
echo "== 3 tiers $(date +%T)"
export ROUND_BASE=$R25
CIHARDEN_UNGATED=true bash dev/ciharden-scan.sh r086-fix-plain ref base 2 $L/fix.jobs > /dev/null 2>&1
sumline r086-fix-plain
bash dev/ciharden-scan.sh r086-fix-ref ref base 2 $L/fix.jobs > /dev/null 2>&1
sumline r086-fix-ref
echo "== 4 OpenBLAS $(date +%T)"
bash dev/ciharden-openblas.sh 0.3.26 lapack > $L/fix-ob26-build.txt 2>&1; echo "build 0.3.26 exit $?"
bash dev/ciharden-openblas.sh 0.3.32 lapack > $L/fix-ob32-build.txt 2>&1; echo "build 0.3.32 exit $?"
for v in 26 32; do
  unset OPENBLAS_CORETYPE
  bash dev/ciharden-scan.sh r086-fix-ob$v ob0.3.$v-lapack-t4 base 2 $L/fix.jobs > /dev/null 2>&1
  sumline r086-fix-ob$v
  grep -h '^blas:' dev/ciharden-log/r086-fix-ob$v-suite/*.txt | awk '{print $2}' | sort | uniq -c
  OPENBLAS_CORETYPE=Haswell bash dev/ciharden-scan.sh r086-fix-ob$v-hsw ob0.3.$v-lapack-t4 base 2 $L/fix.jobs > /dev/null 2>&1
  sumline r086-fix-ob$v-hsw
done
rm -rf dev/ciharden-out
echo "== 5 docs $(date +%T)"
bash dev/rel086-docs-check.sh > $L/fix-docs-check.txt 2>&1
cat $L/fix-docs-check.txt | cut -c1-140
echo "FIX DRIVER END $(date '+%F %T')"
