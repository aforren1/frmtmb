#!/usr/bin/env bash
# Lane ordbeta: the long runs, one after another, at most two R
# processes at a time. Started detached:
#   nohup bash dev/ordbeta-driver.sh > dev/ordbeta-out/driver.log 2>&1 &
# Steps (each writes its own log under dev/release/ or dev/ordbeta-out/):
#   1. tier ordbeta-par: every test file of core and the eight
#      extensions, one file per process, ungated (run-par.sh, N = 2);
#   2. tier ordbeta-sess: each suite in one session, forward, reverse
#      and preload (run-sessions.sh, N = 2);
#   3. OpenBLAS 0.3.26 and 0.3.32 with LAPACK on the files with new
#      exactness assertions;
#   4. tier ordbeta-gated: the gated brms files the lane changed;
#   5. R CMD check --as-cran of core and frmtmb.sample in
#      dev/ordbeta-check/.
# The last line is "DRIVER DONE".
set -u
WT=/c/Users/adf44/source/r/frmtmb-wt-ordbeta
LIB=C:/Users/adf44/source/r/wt-ordbeta-lib
UP=C:/Users/adf44/source/r/uplib-r87
REL=C:/Users/adf44/source/r/rellib-r25
UL=C:/Users/adf44/AppData/Local/R/win-library/4.6
cd "$WT"
export TMP="${TMP:-C:/Users/adf44/AppData/Local/Temp}"
export TEMP="$TMP"
export NOT_CRAN=true
export FRMTMB_RELLIB="$LIB;$UP"
export FRMTMB_STAN_CACHE="$WT/dev/stan-cache"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
stamp() { echo "== $(date '+%Y-%m-%d %H:%M:%S') $*"; }

# 1. the per-file tier, job list built from the test directories now
stamp "step 1: per-file tier"
L="$WT/dev/ordbeta-out/jobs-par.txt"
: > "$L"
for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> "$L"; done
for p in frmtmb.coupling frmtmb.eam frmtmb.latent frmtmb.learn frmtmb.ode \
         frmtmb.sample frmtmb.spatial frmtmb.survival; do
  for f in extensions/$p/tests/testthat/test-*.R; do echo "$p $f" >> "$L"; done
done
echo "jobs: $(wc -l < "$L")"
FRMTMB_BRMS_FIT_TESTS=false bash dev/release/run-par.sh ordbeta-par "$L" 2
tail -1 dev/release/ordbeta-par.log

# 2. sessions
stamp "step 2: sessions"
FRMTMB_BRMS_FIT_TESTS=false bash dev/release/run-sessions.sh ordbeta-sess 2
tail -1 dev/release/ordbeta-sess.log

# 3. OpenBLAS with LAPACK
stamp "step 3: OpenBLAS"
for v in 0.3.26 0.3.32; do
  bash dev/ciharden-openblas.sh "$v" lapack > "dev/ordbeta-out/openblas-$v-build.txt" 2>&1 ||
    echo "OPENBLAS BUILD FAILED $v"
  RS="$WT/dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
  for f in tests/testthat/test-ordbeta.R tests/testthat/test-weights-unbounded.R \
           tests/testthat/test-simulate-density.R tests/testthat/test-nl-family.R; do
    b=$(basename "$f" .R)
    o="dev/ordbeta-out/openblas-$v-$b.txt"
    OPENBLAS_NUM_THREADS=4 "$RS" dev/ordbeta-runtest.R frmtmb "$f" > "$o" 2>&1
    grep "^RESULT\|^BLAS\|openblas" "$o" | tail -2
  done
done

rm -rf dev/ciharden-out

# 4. the gated files the lane changed
stamp "step 4: gated"
G="$WT/dev/ordbeta-out/jobs-gated.txt"
printf '%s\n' "frmtmb tests/testthat/test-brms-likelihood.R" \
  "frmtmb tests/testthat/test-brms-suite-families.R" \
  "frmtmb tests/testthat/test-guardrail1.R" \
  "frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-default-priors-dpar.R" \
  "frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-brms-suite-families.R" > "$G"
FRMTMB_BRMS_FIT_TESTS=true bash dev/release/run-par.sh ordbeta-gated "$G" 2
tail -1 dev/release/ordbeta-gated.log

# 5. R CMD check --as-cran, core then frmtmb.sample
stamp "step 5: R CMD check"
export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:/c/Program Files/R/R-4.6.1/bin:$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_LIBS="$LIB;$UP;$REL;$UL"
CK="$WT/dev/ordbeta-check"
rm -rf "$CK"; mkdir -p "$CK"
cd "$CK"
R CMD build "$WT" > build-core.txt 2>&1 || echo "BUILD FAILED core"
tb=$(ls frmtmb_*.tar.gz 2>/dev/null | head -1)
R CMD check --as-cran "$tb" > check-core.txt 2>&1
grep "^Status" check-core.txt || tail -5 check-core.txt
R CMD build "$WT/extensions/frmtmb.sample" > build-sample.txt 2>&1 ||
  echo "BUILD FAILED sample"
tb=$(ls frmtmb.sample_*.tar.gz 2>/dev/null | head -1)
R CMD check --as-cran "$tb" > check-sample.txt 2>&1
grep "^Status" check-sample.txt || tail -5 check-sample.txt
cd "$WT"
stamp "DRIVER DONE"
