#!/usr/bin/env bash
# Lane nlpole2: the second final driver, after the fix to the "far" keep
# rule (dev/nlpole2-final.sh was the first). Every stage runs at most two
# R processes at once; each stage writes its own logs under
# dev/nlpole2-out/ and one line here when it ends.
#   install  roxygenise and install core into the lane's library
#   tests    test-fit-restart.R on both arms, and dev/nlpole2-mm55.R
#   acc    the acceptance rows on the final build (repro, other, ulp)
#   survey lane nlstop2's survey on both arms (no change, and cost)
#   plain  every test file of core and of the eight extensions, one
#          file per process (job list built from the test dirs now)
#   gated  the gated tier's files (as dev/release/run-gated.ps1 lists)
#   ob     OpenBLAS 0.3.26 and 0.3.32 with LAPACK: the nonlinear test
#          files and the ulp rows
#   sess   each suite in one session, three ways
#   check  R CMD check --as-cran of core
# Usage: nohup bash dev/nlpole2-final2.sh [stages] > dev/nlpole2-out/final2.txt 2>&1 &
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole2 || exit 1
ST="${1:-install,tests,acc,survey,plain,ob,check}"
O=dev/nlpole2-out
LIB=C:/Users/adf44/source/r/wt-nlpole2-lib
has() { case ",$ST," in *",$1,"*) return 0;; esac; return 1; }
stamp() { echo "STAGE $1 $(date '+%Y-%m-%d %H:%M:%S')"; }
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-nlpole2/dev/stan-cache
export NOT_CRAN=true

if has install; then
  stamp "install start"
  bash dev/nlpole2-install.sh
  stamp "install end"
fi

if has tests; then
  stamp "tests start"
  printf "frmtmb tests/testthat/test-fit-restart.R\n" > $O/tfr.jobs
  FRMTMB_RELLIB="$LIB" bash dev/nlpole2-run-par.sh tfr-final $O/tfr.jobs 1 &
  bash dev/nlpole2-run-par.sh tfr-before-final $O/tfr.jobs 1
  wait
  bash dev/nlpole2-r.sh $O/mm55-final.txt dev/nlpole2-mm55.R &
  NLPOLE2_ARM=before bash dev/nlpole2-r.sh $O/mm55-before-final.txt dev/nlpole2-mm55.R
  wait
  stamp "tests end"
fi

if has acc; then
  stamp "acc start"
  bash dev/nlpole2-r.sh $O/acc20-final.txt dev/nlpole2-repro.R expb,hill,logb 1:20 &
  bash dev/nlpole2-r.sh $O/past-final.txt dev/nlpole2-other.R past 9001:9020
  wait
  bash dev/nlpole2-r.sh $O/two-final.txt dev/nlpole2-other.R two,sq 1:20 &
  bash dev/nlpole2-r.sh $O/ulp-final.txt dev/nlpole2-ulp.R
  wait
  stamp "acc end"
fi

if has survey; then
  stamp "survey start"
  # the variable's own name holds "ARM": replace the value and the
  # directory only (the first driver's sed renamed the variable, and both
  # of its arms read the lane's build)
  sed -e 's/NLPOLE2_ARM=ARM/NLPOLE2_ARM=before/' -e 's#-ARM/#-before/#' \
    dev/nlpole2-acc.jobs.tpl > $O/survey-before.jobs
  sed -e 's/NLPOLE2_ARM=ARM/NLPOLE2_ARM=after/' -e 's#-ARM/#-after/#' \
    dev/nlpole2-acc.jobs.tpl > $O/survey-after.jobs
  rm -rf $O/fresh-before $O/fresh2-before $O/scan-before $O/limit-before \
    $O/fresh-after $O/fresh2-after $O/scan-after $O/limit-after
  bash dev/nlpole2-queue.sh $O/survey-before.jobs 2
  bash dev/nlpole2-queue.sh $O/survey-after.jobs 2
  stamp "survey end"
fi

if has plain; then
  stamp "plain start"
  : > $O/plain.jobs
  for f in tests/testthat/test-*.R; do echo "frmtmb $f" >> $O/plain.jobs; done
  for d in extensions/*/; do
    p=$(basename "$d")
    for f in "$d"tests/testthat/test-*.R; do echo "$p $f" >> $O/plain.jobs; done
  done
  FRMTMB_RELLIB="$LIB" bash dev/nlpole2-run-par.sh plain $O/plain.jobs 2
  stamp "plain end"
fi

if has gated; then
  stamp "gated start"
  : > $O/gated.jobs
  for f in tests/testthat/test-bcm-*.R; do echo "frmtmb $f" >> $O/gated.jobs; done
  for n in test-brms-agreement.R test-brms-likelihood.R test-brms-methods.R \
           test-brms-priors.R test-brms-port.R test-rl-example.R \
           test-drmtmb-agreement.R test-fuzz.R; do
    [ -f tests/testthat/$n ] && echo "frmtmb tests/testthat/$n" >> $O/gated.jobs
  done
  for f in tests/testthat/test-brms-suite-*.R; do echo "frmtmb $f" >> $O/gated.jobs; done
  for f in extensions/frmtmb.sample/tests/testthat/test-brms-suite-*.R; do
    echo "frmtmb.sample $f" >> $O/gated.jobs
  done
  echo "frmtmb.learn extensions/frmtmb.learn/tests/testthat/test-stan-identity.R" >> $O/gated.jobs
  echo "frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-loo.R" >> $O/gated.jobs
  echo "frmtmb.sample extensions/frmtmb.sample/tests/testthat/test-sampling-ported.R" >> $O/gated.jobs
  FRMTMB_RELLIB="$LIB" FRMTMB_BRMS_FIT_TESTS=true FRMTMB_DRMTMB_FIT_TESTS=true \
    FRMTMB_FUZZ=true bash dev/nlpole2-run-par.sh gated $O/gated.jobs 2
  stamp "gated end"
fi

if has ob; then
  stamp "ob start"
  for v in 0.3.26 0.3.32; do
    bash dev/ciharden-openblas.sh $v lapack > $O/ob-$v-build.txt 2>&1
    RS="dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
    if [ ! -f "$RS" ]; then echo "OB $v: no Rscript built"; continue; fi
    for f in test-fit-restart.R test-nl-starts-control.R test-nl.R test-nl-start.R; do
      FRMTMB_RELLIB="$LIB" OPENBLAS_NUM_THREADS=4 "$RS" dev/nlpole2-run-tests.R frmtmb tests/testthat/$f > $O/ob-$v-$f.txt 2>&1
      echo "OB $v $(grep -a '^RESULT' $O/ob-$v-$f.txt | tail -1)"
    done
    OPENBLAS_NUM_THREADS=4 "$RS" dev/nlpole2-ulp.R > $O/ob-$v-ulp.txt 2>&1
    echo "OB $v $(grep -c '^ULPSUM' $O/ob-$v-ulp.txt) ULPSUM lines"
  done
  rm -rf dev/ciharden-out
  stamp "ob end"
fi

if has sess; then
  stamp "sess start"
  FRMTMB_RELLIB="$LIB" bash dev/nlpole2-run-sessions.sh sess 2
  stamp "sess end"
fi

if has check; then
  stamp "check start"
  rm -rf $O/../nlpole2-check
  mkdir -p dev/nlpole2-check
  export PATH="/c/Program Files/RStudio/resources/app/bin/quarto/bin/tools:/c/Users/adf44/AppData/Roaming/TinyTeX/bin/windows:$PATH"
  export RSTUDIO_PANDOC="C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
  export _R_CHECK_CRAN_INCOMING_REMOTE_=FALSE
  export R_LIBS="$LIB;C:/Users/adf44/source/r/rellib-r27;C:/Users/adf44/AppData/Local/R/win-library/4.6"
  (cd dev/nlpole2-check &&
     "/c/Program Files/R/R-4.6.1/bin/R.exe" CMD build ../.. > build.txt 2>&1 &&
     "/c/Program Files/R/R-4.6.1/bin/R.exe" CMD check --as-cran frmtmb_*.tar.gz > check.txt 2>&1)
  echo "CHECK $(grep -a '^Status' dev/nlpole2-check/check.txt)"
  stamp "check end"
fi
echo "NLPOLE2 DRIVER DONE"
