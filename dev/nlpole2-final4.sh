#!/usr/bin/env bash
# Lane nlpole2: the fourth final driver, after the fix round of the review
# of 2026-12-06 (the far start for every fit beyond a band, kept only at a
# maximum: no lost standard error, the gradient out of the box at a
# bound). At most two R processes at once; logs under dev/nlpole2-out/,
# one line here per stage.
#   install  roxygenise and install core into the lane's library
#   tests    reference BLAS: test-fit-restart.R on both arms, every
#            test-nl*.R on the lane's build, dev/nlpole2-farcost.R,
#            dev/nlpole2-mm55.R and dev/nlpole2-mmlin.R
#   review   the review's rows: sinh, ebound, farkeep, and the two wall
#            cases (dev/nlpole2-wallcase.R), on both arms where they run
#   acc      the acceptance rows (repro, other past and two, ulp)
#   survey   lane nlstop2's survey on both arms
#   plain    every test file of core and of the eight extensions
#   ob       OpenBLAS 0.3.26 and 0.3.32 with LAPACK: test-fit-restart.R,
#            every test-nl*.R, the ulp and acceptance rows and the far
#            check's rows
#   gated    the gated tier
#   sess     each suite in one session, three ways
#   check    R CMD check --as-cran of core
# Usage: nohup bash dev/nlpole2-final4.sh [stages] > dev/nlpole2-out/final4.txt 2>&1 &
set -u
cd /c/Users/adf44/source/r/frmtmb-wt-nlpole2 || exit 1
ST="${1:-install,tests,review,acc,survey,plain,ob,gated,sess,check}"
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
  FRMTMB_RELLIB="$LIB" bash dev/nlpole2-run-par.sh tfr-f4 $O/tfr.jobs 1 &
  bash dev/nlpole2-run-par.sh tfr-before-f4 $O/tfr.jobs 1
  wait
  : > $O/nl-f4.jobs
  for f in tests/testthat/test-nl*.R; do echo "frmtmb $f" >> $O/nl-f4.jobs; done
  FRMTMB_RELLIB="$LIB" bash dev/nlpole2-run-par.sh nl-f4 $O/nl-f4.jobs 2
  bash dev/nlpole2-r.sh $O/farcost-f4.txt dev/nlpole2-farcost.R &
  bash dev/nlpole2-r.sh $O/mm55-f4.txt dev/nlpole2-mm55.R
  wait
  bash dev/nlpole2-r.sh $O/mmlin-f4.txt dev/nlpole2-mmlin.R
  stamp "tests end"
fi

if has review; then
  stamp "review start"
  bash dev/nlpole2-r.sh $O/rv-sinh-f4.txt dev/reviews/nlpole2-rv-sinh.R &
  RV_ARM=before bash dev/nlpole2-r.sh $O/rv-sinh-before-f4.txt dev/reviews/nlpole2-rv-sinh.R
  wait
  bash dev/nlpole2-r.sh $O/rv-ebound-f4.txt dev/reviews/nlpole2-rv-ebound.R &
  RV_ARM=before bash dev/nlpole2-r.sh $O/rv-ebound-before-f4.txt dev/reviews/nlpole2-rv-ebound.R
  wait
  bash dev/nlpole2-r.sh $O/wallcase-f4.txt dev/nlpole2-wallcase.R &
  bash dev/nlpole2-r.sh $O/rv-farkeep-f4.txt dev/reviews/nlpole2-rv-farkeep.R
  wait
  stamp "review end"
fi

if has acc; then
  stamp "acc start"
  bash dev/nlpole2-r.sh $O/acc20-f4.txt dev/nlpole2-repro.R expb,hill,logb 1:20 &
  bash dev/nlpole2-r.sh $O/past-f4.txt dev/nlpole2-other.R past 9001:9020
  wait
  bash dev/nlpole2-r.sh $O/two-f4.txt dev/nlpole2-other.R two,sq 1:20 &
  bash dev/nlpole2-r.sh $O/ulp-f4.txt dev/nlpole2-ulp.R
  wait
  stamp "acc end"
fi

if has survey; then
  stamp "survey start"
  sed -e 's/NLPOLE2_ARM=ARM/NLPOLE2_ARM=before/' -e 's#-ARM/#-before/#' \
    dev/nlpole2-acc.jobs.tpl > $O/survey-before.jobs
  sed -e 's/NLPOLE2_ARM=ARM/NLPOLE2_ARM=after/' -e 's#-ARM/#-after/#' \
    dev/nlpole2-acc.jobs.tpl > $O/survey-after.jobs
  rm -rf $O/fresh-before $O/fresh2-before $O/scan-before $O/limit-before \
    $O/fresh-after $O/fresh2-after $O/scan-after $O/limit-after
  bash dev/nlpole2-queue.sh $O/survey-before.jobs 2
  bash dev/nlpole2-queue.sh $O/survey-after.jobs 2
  bash dev/nlpole2-accsum.sh before after > $O/accsum4.txt 2>&1
  grep "^ALL\|^COSTSUM" $O/accsum4.txt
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

if has ob; then
  stamp "ob start"
  for v in 0.3.26 0.3.32; do
    bash dev/ciharden-openblas.sh $v lapack > $O/ob-$v-build.txt 2>&1
    RS="dev/ciharden-out/Rob$v-lapack/bin/x64/Rscript.exe"
    if [ ! -f "$RS" ]; then echo "OB $v: no Rscript built"; continue; fi
    export OPENBLAS_NUM_THREADS=4
    for f in tests/testthat/test-fit-restart.R tests/testthat/test-nl*.R; do
      b=$(basename $f)
      FRMTMB_RELLIB="$LIB" "$RS" dev/nlpole2-run-tests.R frmtmb $f > $O/ob4-$v-$b.txt 2>&1
      echo "OB $v $(grep -a '^RESULT' $O/ob4-$v-$b.txt | tail -1)"
    done
    "$RS" dev/nlpole2-ulp.R > $O/ob4-$v-ulp.txt 2>&1
    "$RS" dev/nlpole2-repro.R expb,hill,logb 1:20 > $O/ob4-$v-acc20.txt 2>&1
    "$RS" dev/nlpole2-other.R past 9001:9020 > $O/ob4-$v-past.txt 2>&1
    "$RS" dev/nlpole2-other.R two,sq 1:20 > $O/ob4-$v-two.txt 2>&1
    "$RS" dev/nlpole2-farcost.R > $O/ob4-$v-farcost.txt 2>&1
    echo "OB $v $(grep -c '^ULPSUM' $O/ob4-$v-ulp.txt) ULPSUM lines; $(tail -1 $O/ob4-$v-farcost.txt)"
    unset OPENBLAS_NUM_THREADS
  done
  rm -rf dev/ciharden-out
  stamp "ob end"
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

if has sess; then
  stamp "sess start"
  FRMTMB_RELLIB="$LIB" bash dev/nlpole2-run-sessions.sh sess 2
  stamp "sess end"
fi

if has check; then
  stamp "check start"
  rm -rf dev/nlpole2-check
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
