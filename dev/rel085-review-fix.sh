#!/usr/bin/env bash
# The release review's fixes (dev/reviews/2026-12-01-rel085.md, F1 and
# F4) on the merged build, one driver, at most 2 R processes:
#   1. roxygen of core (man/ranef.Rd), then R CMD INSTALL of core and of
#      frmtmb.sample (whose installed help came from the first roxygen)
#      into rellib-r24;
#   2. the reached test files (dev/rel085-log/fix.jobs: the four the
#      review names, the new test-ranef-centered.R, the emmeans and
#      ranef files, every file that calls ranef(), coef() or emmeans()
#      on a slope far from zero), every gate on, on rellib-r24, then on
#      rellib-r23 (the new test fails there);
#   3. OpenBLAS 0.3.26 and 0.3.32 with LAPACK, CORETYPE unset and
#      Haswell, on the four files of dev/rel085-log/fixob.jobs; the R
#      copies deleted after;
#   4. the review's probes on rellib-r24: part D (ranef() at 3000
#      groups), part B (ranef_dense_max = 500), part H (emmeans() at 3000
#      groups), one R process each;
#   5. the commit script's dry run.
# Final line "REVIEW FIX END".
#   nohup bash dev/rel085-review-fix.sh > dev/rel085-log/review-fix.txt 2>&1 &
cd C:/Users/adf44/source/r/frmtmb-wt-rel085 || exit 1
. dev/rel085-env.sh
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r24
export REL085_LIB=C:/Users/adf44/source/r/rellib-r24
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
L=dev/rel085-log
echo "== 1 roxygen and install $(date '+%F %T')"
snap() { find man -type f | sort | xargs md5sum | sed 's/\*//'; }
snap > $L/fix-man-1.txt
"$RS" dev/rel085-rox.R frmtmb > $L/fix-rox.txt 2>&1; echo "rox exit $?"
snap > $L/fix-man-2.txt
echo "man files moved: $(diff $L/fix-man-1.txt $L/fix-man-2.txt | grep '^>' | awk '{print $2}' | tr '\n' ' ')"
R_LIBS="$REL085_LIB;C:/Users/adf44/AppData/Local/R/win-library/4.6" "$R" CMD INSTALL \
  --library="$REL085_LIB" --no-multiarch . > $L/fix-install-core.txt 2>&1
echo "install core exit $?: $(grep -E 'DONE|ERROR' $L/fix-install-core.txt | tail -1)"
R_LIBS="$REL085_LIB;C:/Users/adf44/AppData/Local/R/win-library/4.6" "$R" CMD INSTALL \
  --library="$REL085_LIB" --no-multiarch extensions/frmtmb.sample > $L/fix-install-sample.txt 2>&1
echo "install sample exit $?: $(grep -E 'DONE|ERROR' $L/fix-install-sample.txt | tail -1)"
"$RS" dev/rel085-libcheck.R
echo "== 2 tests $(date '+%F %T')"
bash dev/ciharden-scan.sh r085-fix ref base 2 $L/fix.jobs > /dev/null 2>&1
cat dev/ciharden-log/r085-fix.sum
grep -h '^lib:' dev/ciharden-log/r085-fix-suite/*.txt | awk '{print $4}' | sort | uniq -c
ROUND_BASE=C:/Users/adf44/source/r/rellib-r23 bash dev/ciharden-scan.sh r085-fix-r23 ref base 2 $L/fix.jobs > /dev/null 2>&1
cat dev/ciharden-log/r085-fix-r23.sum
grep -h '^lib:' dev/ciharden-log/r085-fix-r23-suite/*.txt | awk '{print $4}' | sort | uniq -c
echo "== 3 OpenBLAS $(date '+%F %T')"
bash dev/ciharden-openblas.sh 0.3.26 lapack > $L/fix-ob26-build.txt 2>&1; echo "build 0.3.26 exit $?"
bash dev/ciharden-openblas.sh 0.3.32 lapack > $L/fix-ob32-build.txt 2>&1; echo "build 0.3.32 exit $?"
for v in 26 32; do
  unset OPENBLAS_CORETYPE
  bash dev/ciharden-scan.sh r085-fixob$v ob0.3.$v-lapack-t4 base 2 $L/fixob.jobs > /dev/null 2>&1
  OPENBLAS_CORETYPE=Haswell bash dev/ciharden-scan.sh r085-fixob$v-hsw ob0.3.$v-lapack-t4 base 2 $L/fixob.jobs > /dev/null 2>&1
done
unset OPENBLAS_CORETYPE
for r in fixob26 fixob26-hsw fixob32 fixob32-hsw; do
  echo "-- $r"; cat dev/ciharden-log/r085-$r.sum
  grep -h '^blas:' dev/ciharden-log/r085-$r-suite/*.txt | awk '{print $2}' | sort | uniq -c
  grep -h '^lib:' dev/ciharden-log/r085-$r-suite/*.txt | awk '{print $4}' | sort | uniq -c
done
rm -rf dev/ciharden-out
echo "== 4 probes $(date '+%F %T')"
for part in D B H; do
  "$RS" dev/reviews/rel085-review-probe.R $part C:/Users/adf44/source/r/rellib-r24 > $L/fix-probe-$part.txt 2>&1
  echo "part $part exit $?"; grep -v '^PROBE END' $L/fix-probe-$part.txt
done
echo "== 5 dry run $(date '+%F %T')"
bash dev/rel085-commit.sh --dry-run > $L/commit-dry-2.txt 2>&1; echo "dry run exit $?"
cat $L/commit-dry-2.txt
echo "REVIEW FIX END $(date '+%F %T')"
