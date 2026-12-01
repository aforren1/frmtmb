#!/usr/bin/env bash
# After the short check of the release review
# (dev/reviews/2026-12-01-rel085-short.md), L1 and L2: joint_lossy_warn()
# names ranef() and coef() only where they read the lossy joint
# (re_centered_exact()); test-ranef-centered.R gains the case above
# joint_root_limit(). One driver, at most 2 R processes: roxygen and
# install of core; test-ranef-centered.R and the files that match the
# warning (test-slope-center.R) or check message templates
# (test-message-uniqueness.R, test-conditions-census.R) on rellib-r24,
# every gate on; OpenBLAS 0.3.26 and 0.3.32 with LAPACK, CORETYPE unset
# and Haswell, on test-ranef-centered.R (copies deleted after); the
# commit script's dry run.
# Final line "REVIEW FIX3 END".
#   nohup bash dev/rel085-review-fix3.sh > dev/rel085-log/review-fix3.txt 2>&1 &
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
snap > $L/fix3-man-1.txt
"$RS" dev/rel085-rox.R frmtmb > $L/fix3-rox.txt 2>&1; echo "rox exit $?"
snap > $L/fix3-man-2.txt
echo "man files moved: $(diff $L/fix3-man-1.txt $L/fix3-man-2.txt | grep '^>' | awk '{print $3}' | tr '\n' ' ')"
R_LIBS="$REL085_LIB;C:/Users/adf44/AppData/Local/R/win-library/4.6" "$R" CMD INSTALL \
  --library="$REL085_LIB" --no-multiarch . > $L/fix3-install-core.txt 2>&1
echo "install core exit $?: $(grep -E 'DONE|ERROR' $L/fix3-install-core.txt | tail -1)"
"$RS" dev/rel085-libcheck.R | head -1
echo "== 2 tests $(date '+%F %T')"
bash dev/ciharden-scan.sh r085-fix3 ref base 2 $L/fix3.jobs > /dev/null 2>&1
cat dev/ciharden-log/r085-fix3.sum
grep -h '^lib:' dev/ciharden-log/r085-fix3-suite/*.txt | awk '{print $4}' | sort | uniq -c
echo "== 3 OpenBLAS $(date '+%F %T')"
bash dev/ciharden-openblas.sh 0.3.26 lapack > $L/fix3-ob26-build.txt 2>&1; echo "build 0.3.26 exit $?"
bash dev/ciharden-openblas.sh 0.3.32 lapack > $L/fix3-ob32-build.txt 2>&1; echo "build 0.3.32 exit $?"
for v in 26 32; do
  unset OPENBLAS_CORETYPE
  bash dev/ciharden-scan.sh r085-fix3ob$v ob0.3.$v-lapack-t4 base 2 $L/fix3ob.jobs > /dev/null 2>&1
  OPENBLAS_CORETYPE=Haswell bash dev/ciharden-scan.sh r085-fix3ob$v-hsw ob0.3.$v-lapack-t4 base 2 $L/fix3ob.jobs > /dev/null 2>&1
done
unset OPENBLAS_CORETYPE
for r in fix3ob26 fix3ob26-hsw fix3ob32 fix3ob32-hsw; do
  echo "-- $r"; cat dev/ciharden-log/r085-$r.sum
  grep -h '^blas:' dev/ciharden-log/r085-$r-suite/*.txt | awk '{print $2}' | sort | uniq -c
  grep -h '^lib:' dev/ciharden-log/r085-$r-suite/*.txt | awk '{print $4}' | sort | uniq -c
done
rm -rf dev/ciharden-out
echo "== 5 dry run $(date '+%F %T')"
bash dev/rel085-commit.sh --dry-run > $L/commit-dry-4.txt 2>&1; echo "dry run exit $?"
cat $L/commit-dry-4.txt
echo "REVIEW FIX3 END $(date '+%F %T')"
