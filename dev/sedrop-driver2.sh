#!/usr/bin/env bash
# Lane sedrop (round R1), punch list: the reruns after the weak-prior fix,
# one after another, at most two R processes at a time. Final line
# "DRIVER2 DONE".
#   nohup bash dev/sedrop-driver2.sh > dev/sedrop-out/driver2.log 2>&1 &
# 1. the [JOIN] sample on the lane build again, and its comparison;
# 2. every core test file, one R process per file, two at a time;
# 3. each of the nine suites in one session (forward order);
# 4. the two new test files under OpenBLAS 0.3.26 and 0.3.32 with LAPACK
#    (dev/ciharden-openblas.sh), then dev/ciharden-out/ removed;
# 5. R CMD check --as-cran of core.
cd /c/Users/adf44/source/r/frmtmb-wt-sedrop || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-sedrop/dev/stan-cache
LIBS="C:/Users/adf44/source/r/wt-sedrop-lib;C:/Users/adf44/source/r/rellib-r29"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/sedrop-out
echo "DRIVER2 START $(date +%T) pid $$"

rm -rf $O/join2-def $O/join2-ctl
echo "== join DEFECT $(date +%T)"
FC_MAX_DRAWS=5 bash dev/sedrop-corpus/run-all.sh "$LIBS" $O/join2-def DEFECT 0
echo "== join CONTROL $(date +%T)"
FC_MAX_DRAWS=1 bash dev/sedrop-corpus/run-all.sh "$LIBS" $O/join2-ctl CONTROL 0
"$RS" dev/sedrop-join-compare.R $O/join2-def $O/join2-ctl > $O/join2-compare.log 2>&1
echo "== join compare: $(tail -n 1 $O/join2-compare.log) $(date +%T)"

export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
list=$O/core2-files.list
: > "$list"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$list"; done
echo "== core files $(wc -l < "$list") $(date +%T)"
rm -rf $O/files2
bash dev/sedrop-files.sh after "$list" $O/files2
echo "== core files: $(tail -n 1 $O/files2/results.log) $(date +%T)"

echo "== sessions $(date +%T)"
rm -rf $O/sessions2; mkdir -p $O/sessions2
export FRMTMB_RELLIB="$LIBS"
i=0
for p in frmtmb frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn \
         frmtmb.ode frmtmb.sample frmtmb.spatial frmtmb.survival; do
  i=$((i + 1))
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
  ( R_PARALLEL_PORT=$((11700 + i)) "$RS" dev/release/run-session.R "$p" forward \
      > "$O/sessions2/$p.txt" 2>&1 ) &
done
wait
for p in frmtmb frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn \
         frmtmb.ode frmtmb.sample frmtmb.spatial frmtmb.survival; do
  echo "$p $(grep -a '^SESSION' $O/sessions2/$p.txt | tail -1)"
done > $O/sessions2/summary.log
cat $O/sessions2/summary.log
unset FRMTMB_RELLIB

echo "== openblas $(date +%T)"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh $v lapack > $O/ob2-$v-build.log 2>&1
  echo "build $v rc=$?"
  for t in se-precedence separation-prior; do
    OPENBLAS_NUM_THREADS=4 dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe \
      dev/sedrop-test1.R after frmtmb tests/testthat/test-$t.R \
      > $O/ob2-$v-$t.log 2>&1
    grep -a "^R:\|^RESULT" $O/ob2-$v-$t.log
  done
done
rm -rf dev/ciharden-out

echo "== check $(date +%T)"
bash dev/sedrop-check.sh frmtmb > $O/check2.log 2>&1
tail -n 3 $O/check2.log
if [ -d dev/sedrop-check/frmtmb/frmtmb.Rcheck ]; then
  cp dev/sedrop-check/frmtmb/frmtmb.Rcheck/00check.log dev/sedrop-check/frmtmb/00check.log
  rm -rf dev/sedrop-check/frmtmb/frmtmb.Rcheck dev/sedrop-check/frmtmb/*.tar.gz
fi
echo "DRIVER2 DONE $(date +%T)"
