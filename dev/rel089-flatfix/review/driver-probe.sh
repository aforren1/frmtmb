#!/usr/bin/env bash
# Review of the flat fix: probes 1 to 4, the warning probe on the five
# files that let warnings through, and the 11 core files with
# test-cert-flat.R, one file per process. Two R processes at a time.
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export NOT_CRAN=true TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
O=dev/rel089-flatfix/review/out
mkdir -p $O/tests $O/warn
lane() {
  for job in $1; do
    case $job in
      probe*) "$R" dev/rel089-flatfix/review/$job.R > $O/$job.log 2>&1 ;;
      warn:*) f=${job#warn:}; "$R" dev/rel089-flatfix/review/warnprobe.R $f x > $O/warn/$f.log 2>&1 ;;
      test:*) f=${job#test:}; "$R" dev/release/run-tests.R frmtmb $ROOT/tests/testthat/$f > $O/tests/$f.txt 2>&1 ;;
    esac
    echo "$job rc=$? $(date +%T)"
  done
}
A="probe1 probe3 warn:test-se-lost-re-predict.R warn:test-se-conv.R warn:test-cs-factor.R test:test-se-limit.R test:test-se-reparam.R test:test-slope-center.R test:test-se-tier.R test:test-family-fitend.R test:test-se-flags.R"
B="probe2 probe4 warn:test-ordbeta.R warn:test-fit-restart.R test:test-cert-flat.R test:test-optrap.R test:test-mixture-refcat-na.R test:test-design-offset.R test:test-gp-white-limit.R test:test-se-check.R"
lane "$A" &
pa=$!
lane "$B" &
pb=$!
wait $pa $pb
grep -h "^RESULT" $O/tests/*.txt
echo "REVIEW PROBE DRIVER DONE $(date '+%F %T')"
