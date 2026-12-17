#!/usr/bin/env bash
# The 0.90.0 consolidation's one-process jobs after the [JOIN]
# (dev/rel090-chainb.sh), beside the two of dev/rel090-chain.sh:
#   audit    lane certlow's flat-loss audit (its 64 files, its tracer,
#            rellib-r32), and its summary
#   rojoin   the [JOIN] cases whose merged-build row carries an edge
#            warning, refitted under the run-off tracer
#            (dev/rel090-out/runoff-trace.R): fits with reason runoff or
#            thres_unplaced, and what the start check did on them
#   rosuite  core's suite under the same tracer (NOT_CRAN, one session)
#   nljoin   the nonlinear [JOIN] cases, nl_limit on and off the skip list
#   nlfiles  the suite files whose fits carry nl_limit, skip on and off
#   floors   frmtmb.spatial (floor 0.89.0) and frmtmb.survival on
#            rellib-r31's core: spatial as shipped; survival with its
#            floor lowered to 0.89.0 in a scratch copy (its tests must
#            fail), and as shipped (its install must refuse 0.89.1)
# Progress lines go to dev/rel090-log/chainc.txt; the last is "CHAINC END".
#   bash dev/rel090-chainc.sh [phase ...]
set -u
. C:/Users/adf44/source/r/frmtmb-wt-r90merge/dev/rel090-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-r90merge || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
O=dev/rel090-out
L=dev/rel090-log
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R="/c/Program Files/R/R-4.6.1/bin/R.exe"
note() { echo "$(date '+%F %T') CHAINC $*" >> $L/chainc.txt; }
for ph in ${*:-audit rojoin rosuite nljoin nlfiles floors}; do
  note "phase $ph start"
  case "$ph" in
    audit)
      export CERTLOW_AUDIT_DIR=C:/Users/adf44/source/r/frmtmb-wt-r90merge/dev/rel090-out/audit
      rm -rf $O/audit $O/audit-out; mkdir -p $O/audit $O/audit-out
      JL=$L/audit-jobs.txt; : > "$JL"
      while read -r n pf; do
        p=${pf%%--*}; f=${pf#*--}
        if [ "$p" = frmtmb ]; then echo "$p tests/testthat/$f" >> "$JL"
        else echo "$p extensions/$p/tests/testthat/$f" >> "$JL"; fi
      done < $O/audit-files.txt
      echo "frmtmb tests/testthat/test-conditions.R" >> "$JL"
      echo "frmtmb tests/testthat/test-registry-helper.R" >> "$JL"
      while read -r p f; do
        [ -f "$f" ] || { note "MISSING $f"; continue; }
        NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true "$RS" $O/audit-run.R "$p" "$f" < /dev/null \
          > "$O/audit-out/$p--$(basename "$f" .R).txt" 2>&1
      done < "$JL"
      unset CERTLOW_AUDIT_DIR
      note "audit files $(wc -l < "$JL"), RESULT lines $(grep -al '^RESULT' $O/audit-out/*.txt | wc -l), passes $(cat $O/audit-out/*.txt | grep -a '^RESULT' | sed 's/.*pass=\([0-9]*\).*/\1/' | awk '{s+=$1} END {print s}')"
      grep -ah '^RESULT' $O/audit-out/*.txt | grep -v 'fail=0 err=0 skip=[0-9]* warn=0' | head -20 >> $L/chainc.txt
      "$RS" $O/audit-sum.R $O/audit > $L/audit-sum.txt 2>&1
      tail -n 3 $L/audit-sum.txt >> $L/chainc.txt;;
    rojoin)
      awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
                  $c["wcls"] ~ /frmtmb_cert_edge/ || $c["mcls"] ~ /frmtmb_cert_edge/ { print $1 }' \
        $O/join-r32/results.tsv | sort -u > $L/rojoin-ids.txt
      note "rojoin ids $(wc -l < $L/rojoin-ids.txt)"
      rm -rf $O/rojoin; mkdir -p $O/rojoin
      bash dev/fitcorpus/rscript.sh $O/runoff-trace.R join $L/rojoin.tsv $L/rojoin-ids.txt $O/rojoin > $L/rojoin.txt 2>&1
      note "rojoin $(tail -n 2 $L/rojoin.txt | head -1); rows $(($(wc -l < $L/rojoin.tsv) - 1))";;
    rosuite)
      bash dev/fitcorpus/rscript.sh $O/runoff-trace.R suite $L/rosuite.tsv > $L/rosuite.txt 2>&1
      note "rosuite $(grep '^files' $L/rosuite.txt); rows $(($(wc -l < $L/rosuite.tsv) - 1))";;
    nljoin)
      # main's nl_limit measurement (b): the nonlinear [JOIN] cases with
      # the shipped skip list and with nl_limit taken off it
      grep -l 'nl = TRUE' $O/corpus/cases/*.R | xargs -n1 basename | sed 's/\.R$//' > $L/nljoin-ids.txt
      for arm in on off; do
        rm -rf $O/nljoin-$arm; mkdir -p $O/nljoin-$arm
        if [ $arm = off ]; then export RT_NOMAX_DROP=nl_limit; else unset RT_NOMAX_DROP; fi
        bash dev/fitcorpus/rscript.sh $O/runoff-trace.R join $L/nljoin-$arm.tsv $L/nljoin-ids.txt $O/nljoin-$arm > $L/nljoin-$arm.txt 2>&1
        unset RT_NOMAX_DROP
        note "nljoin $arm: $(grep '^nomax list' $L/nljoin-$arm.txt); $(tail -n 2 $L/nljoin-$arm.txt | head -1); trace rows $(($(wc -l < $L/nljoin-$arm.tsv) - 1))"
      done;;
    nlfiles)
      # main's nl_limit measurement (c): every suite file where a fit
      # carries nl_limit (rosuite's trace, and the extension files with a
      # nonlinear formula traced here), with the skip on and off
      { awk -F'\t' 'NR > 1 && $5 ~ /nl_limit/ { print $2 }' $L/rosuite.tsv | sort -u |
          sed "s#^#frmtmb C:/Users/adf44/source/r/frmtmb-wt-r90merge/tests/testthat/#"; } > $L/nlfiles.jobs
      grep -l 'nl = TRUE' extensions/*/tests/testthat/test-*.R | while read -r f; do
        echo "$(echo "$f" | cut -d/ -f2) C:/Users/adf44/source/r/frmtmb-wt-r90merge/$f"; done > $L/nlext.jobs
      NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true bash dev/fitcorpus/rscript.sh $O/runoff-trace.R files $L/nlext-on.tsv $L/nlext.jobs > $L/nlext-on.txt 2>&1
      awk -F'\t' 'NR > 1 && $5 ~ /nl_limit/ { print $2 }' $L/nlext-on.tsv | sort -u | while read -r b; do
        grep "/$b\$" $L/nlext.jobs; done >> $L/nlfiles.jobs
      note "nlfiles: $(wc -l < $L/nlfiles.jobs) files ($(grep -c '^RESULT' $L/nlext-on.txt) extension files traced)"
      for arm in on off; do
        if [ $arm = off ]; then export RT_NOMAX_DROP=nl_limit; else unset RT_NOMAX_DROP; fi
        NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true bash dev/fitcorpus/rscript.sh $O/runoff-trace.R files $L/nlfiles-$arm.tsv $L/nlfiles.jobs > $L/nlfiles-$arm.txt 2>&1
        unset RT_NOMAX_DROP
        note "nlfiles $arm: $(grep '^nomax list' $L/nlfiles-$arm.txt)"
        grep '^RESULT' $L/nlfiles-$arm.txt >> $L/chainc.txt
      done;;
    floors)
      B=C:/Users/adf44/source/r/rellib-r31
      U=C:/Users/adf44/AppData/Local/R/win-library/4.6
      rm -rf $O/floor-spatial-lib $O/floor-survival-lib $O/floor-survival-real $O/floor-src
      mkdir -p $O/floor-spatial-lib $O/floor-survival-lib $O/floor-survival-real $O/floor-src
      R_LIBS="$B;$U" "$R" CMD INSTALL --library=$O/floor-spatial-lib --no-multiarch extensions/frmtmb.spatial > $L/floor-spatial-install.txt 2>&1
      note "spatial install: $(grep -E 'DONE|ERROR' $L/floor-spatial-install.txt | tail -1)"
      cp -r extensions/frmtmb.survival $O/floor-src/
      sed -i 's/frmtmb (>= 0\.90\.0)/frmtmb (>= 0.89.0)/' $O/floor-src/frmtmb.survival/DESCRIPTION
      R_LIBS="$B;$U" "$R" CMD INSTALL --library=$O/floor-survival-lib --no-multiarch $O/floor-src/frmtmb.survival > $L/floor-survival-install.txt 2>&1
      note "survival (floor lowered) install: $(grep -E 'DONE|ERROR' $L/floor-survival-install.txt | tail -1)"
      R_LIBS="$B;$U" "$R" CMD INSTALL --library=$O/floor-survival-real --no-multiarch extensions/frmtmb.survival > $L/floor-survival-real.txt 2>&1
      note "survival (as shipped) install on 0.89.1: $(grep -E 'DONE|ERROR|required' $L/floor-survival-real.txt | head -2 | tr '\n' ' ')"
      for e in spatial survival; do
        : > $L/floor-$e.jobs
        for f in extensions/frmtmb.$e/tests/testthat/test-*.R; do echo "frmtmb.$e $PWD/$f" >> $L/floor-$e.jobs; done
        ROUND_BASE=$B bash dev/ciharden-scan.sh r090-floor-$e ref C:/Users/adf44/source/r/frmtmb-wt-r90merge/$O/floor-$e-lib 1 $L/floor-$e.jobs > /dev/null 2>&1
        note "floor $e: $(tail -1 dev/ciharden-log/r090-floor-$e.sum)"
        grep -v 'fail=0 err=0 skip=[0-9]* warn=0' dev/ciharden-log/r090-floor-$e.sum | head -20 >> $L/chainc.txt
        grep -h '^lib:' dev/ciharden-log/r090-floor-$e-suite/*.txt | awk '{print $2, $3, $4, $6, $7, $8}' | sort | uniq -c >> $L/chainc.txt
      done;;
    *) note "unknown phase $ph";;
  esac
  note "phase $ph end"
done
note END
echo "CHAINC END $(date '+%F %T')"
