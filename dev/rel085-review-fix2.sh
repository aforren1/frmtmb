#!/usr/bin/env bash
# After dev/rel085-review-fix.sh: re_cov_ctx() on a centered fit reads
# the centered sdreport's jointPrecision directly, so the sparse route
# skips joint_reader_check()'s dense probe (31.6 of 35.7 s of ranef() at
# 3000 groups, dev/rel085-log/ranef-prof.txt). One driver, at most 2 R
# processes: roxygen and install of core; the 19 files of
# dev/rel085-log/fix.jobs on rellib-r24, every gate on; OpenBLAS 0.3.26
# and 0.3.32 with LAPACK, CORETYPE unset and Haswell, on the four files
# of dev/rel085-log/fixob.jobs (copies deleted after); the ranef()
# profile (dev/rel085-ranef-prof.R); the review's probes D, B and H; the
# emmeans() profile (dev/rel085-emm-prof.R); the commit script's dry run.
# Final line "REVIEW FIX2 END".
#   nohup bash dev/rel085-review-fix2.sh > dev/rel085-log/review-fix2.txt 2>&1 &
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
snap > $L/fix2-man-1.txt
"$RS" dev/rel085-rox.R frmtmb > $L/fix2-rox.txt 2>&1; echo "rox exit $?"
snap > $L/fix2-man-2.txt
echo "man files moved: $(diff $L/fix2-man-1.txt $L/fix2-man-2.txt | grep '^>' | awk '{print $3}' | tr '\n' ' ')"
R_LIBS="$REL085_LIB;C:/Users/adf44/AppData/Local/R/win-library/4.6" "$R" CMD INSTALL \
  --library="$REL085_LIB" --no-multiarch . > $L/fix2-install-core.txt 2>&1
echo "install core exit $?: $(grep -E 'DONE|ERROR' $L/fix2-install-core.txt | tail -1)"
"$RS" dev/rel085-libcheck.R | head -1
echo "== 2 tests $(date '+%F %T')"
bash dev/ciharden-scan.sh r085-fix2 ref base 2 $L/fix.jobs > /dev/null 2>&1
cat dev/ciharden-log/r085-fix2.sum
grep -h '^lib:' dev/ciharden-log/r085-fix2-suite/*.txt | awk '{print $4}' | sort | uniq -c
echo "== 3 OpenBLAS $(date '+%F %T')"
bash dev/ciharden-openblas.sh 0.3.26 lapack > $L/fix2-ob26-build.txt 2>&1; echo "build 0.3.26 exit $?"
bash dev/ciharden-openblas.sh 0.3.32 lapack > $L/fix2-ob32-build.txt 2>&1; echo "build 0.3.32 exit $?"
for v in 26 32; do
  unset OPENBLAS_CORETYPE
  bash dev/ciharden-scan.sh r085-fix2ob$v ob0.3.$v-lapack-t4 base 2 $L/fixob.jobs > /dev/null 2>&1
  OPENBLAS_CORETYPE=Haswell bash dev/ciharden-scan.sh r085-fix2ob$v-hsw ob0.3.$v-lapack-t4 base 2 $L/fixob.jobs > /dev/null 2>&1
done
unset OPENBLAS_CORETYPE
for r in fix2ob26 fix2ob26-hsw fix2ob32 fix2ob32-hsw; do
  echo "-- $r"; cat dev/ciharden-log/r085-$r.sum
  grep -h '^blas:' dev/ciharden-log/r085-$r-suite/*.txt | awk '{print $2}' | sort | uniq -c
  grep -h '^lib:' dev/ciharden-log/r085-$r-suite/*.txt | awk '{print $4}' | sort | uniq -c
done
rm -rf dev/ciharden-out
echo "== 4 timings $(date '+%F %T')"
"$RS" dev/rel085-ranef-prof.R > $L/fix2-ranef-prof.txt 2>&1; echo "ranef profile exit $?"
grep -v '^PROF END' $L/fix2-ranef-prof.txt | head -20
for part in D B H; do
  "$RS" dev/reviews/rel085-review-probe.R $part C:/Users/adf44/source/r/rellib-r24 > $L/fix2-probe-$part.txt 2>&1
  echo "part $part exit $?"; grep -v '^PROBE END' $L/fix2-probe-$part.txt
done
"$RS" dev/rel085-emm-prof.R > $L/fix2-emm-prof.txt 2>&1; echo "emmeans profile exit $?"
grep -v '^PROF END' $L/fix2-emm-prof.txt
echo "== 5 dry run $(date '+%F %T')"
bash dev/rel085-commit.sh --dry-run > $L/commit-dry-3.txt 2>&1; echo "dry run exit $?"
cat $L/commit-dry-3.txt
echo "REVIEW FIX2 END $(date '+%F %T')"
