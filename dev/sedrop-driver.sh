#!/usr/bin/env bash
# Lane sedrop (round R1): the long runs, one after another, at most two R
# processes at a time. Final line "DRIVER DONE".
#   nohup bash dev/sedrop-driver.sh > dev/sedrop-out/driver.log 2>&1 &
# 1. the [JOIN] sample on the lane build (DEFECT draws 0 to 4, CONTROL
#    draw 0), with the corpus copy's run-all.sh, then the comparison
#    with the 0.88.0 baseline;
# 2. every test file of core and the eight extensions, one R process per
#    file, two at a time (job list built from the test directories now);
# 3. each suite in one session (forward order), two at a time;
# 4. R CMD check --as-cran of core.
cd /c/Users/adf44/source/r/frmtmb-wt-sedrop || exit 1
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-sedrop/dev/stan-cache
LIBS="C:/Users/adf44/source/r/wt-sedrop-lib;C:/Users/adf44/source/r/rellib-r29"
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/sedrop-out
echo "DRIVER START $(date +%T) pid $$"

echo "== join DEFECT $(date +%T)"
FC_MAX_DRAWS=5 bash dev/sedrop-corpus/run-all.sh "$LIBS" $O/join-def DEFECT 0
echo "== join CONTROL $(date +%T)"
FC_MAX_DRAWS=1 bash dev/sedrop-corpus/run-all.sh "$LIBS" $O/join-ctl CONTROL 0
"$RS" dev/sedrop-join-compare.R $O/join-def $O/join-ctl > $O/join-compare.log 2>&1
echo "== join compare: $(tail -n 1 $O/join-compare.log) $(date +%T)"

export NOT_CRAN=true
export FRMTMB_BRMS_FIT_TESTS=true
list=$O/all-files.list
: > "$list"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$list"; done
for p in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn frmtmb.ode \
         frmtmb.sample frmtmb.spatial frmtmb.survival; do
  for f in extensions/$p/tests/testthat/test-*.R; do echo "$p $f" >> "$list"; done
done
echo "== files $(wc -l < "$list") $(date +%T)"
bash dev/sedrop-files.sh after "$list" $O/files
echo "== files: $(tail -n 1 $O/files/results.log) $(date +%T)"

echo "== sessions $(date +%T)"
mkdir -p $O/sessions
export FRMTMB_RELLIB="$LIBS"
i=0
for p in frmtmb frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn \
         frmtmb.ode frmtmb.sample frmtmb.spatial frmtmb.survival; do
  i=$((i + 1))
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 2; done
  ( R_PARALLEL_PORT=$((11600 + i)) "$RS" dev/release/run-session.R "$p" forward \
      > "$O/sessions/$p.txt" 2>&1 ) &
done
wait
for p in frmtmb frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn \
         frmtmb.ode frmtmb.sample frmtmb.spatial frmtmb.survival; do
  echo "$p $(grep -a '^SESSION' $O/sessions/$p.txt | tail -1)"
done > $O/sessions/summary.log
cat $O/sessions/summary.log
unset FRMTMB_RELLIB

echo "== check $(date +%T)"
bash dev/sedrop-check.sh frmtmb > $O/check.log 2>&1
tail -n 3 $O/check.log
echo "DRIVER DONE $(date +%T)"
