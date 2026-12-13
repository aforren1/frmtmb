#!/usr/bin/env bash
# The 0.89.0 consolidation's corpus and acceptance runs, ONE R process at a
# time, beside dev/rel089-chain.sh (two at a time), so that the machine
# holds at most three.
#   corpus   every case of dev/fitcorpus/ (DEFECT, CONTROL, NOREPRO) at
#            every draw on rellib-r30, one process per case, no trace;
#            then the CONTROL cases on rellib-r29 the same way, for the
#            cost; then dev/rel089-corpus-score.R against 0.88.0's
#            baseline
#   caught   dev/rel089-caught.R: the 197 draws 0.88.0 fitted wrong with
#            no warning, fitted again, with the checks that catch them
#   accept   the other R1 acceptance items by the lanes' scripts, copied
#            into dev/rel089-kt/: run R2 (rellib-r30 and rellib-r29), run
#            R3 (hmm_starts "tight"), the precedence script, and the
#            nested-quadrature script (rellib-r30), then its scoring
# Progress lines go to dev/rel089-log/chainb.txt; the last is "CHAINB END".
#   bash dev/rel089-chainb.sh [phase ...]
set -u
ROOT=/c/Users/adf44/source/r/frmtmb-wt-rel089
. "$ROOT/dev/rel089-env.sh"
cd "$ROOT" || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=$ROOT/dev/stan-cache
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R=C:/Users/adf44/source/r
NEW=$R/rellib-r30
OLD=$R/rellib-r29
L=dev/rel089-log
C=dev/rel089-corpus
K=dev/rel089-kt
mkdir -p $C $K/out
note() { echo "$(date '+%F %T') CHAINB $*" >> $L/chainb.txt; }
corpus_run() {  # lib out ids...
  local lib="$1" out="$2"; shift 2
  mkdir -p "$out/logs"
  for id in "$@"; do
    bash dev/fitcorpus/rscript.sh dev/fitcorpus/run.R "$lib" "$out" "$id" 0 \
      > "$out/logs/$id.log" 2>&1
  done
  bash dev/fitcorpus/rscript.sh dev/fitcorpus/bind.R "$out" > "$out/logs/bind.log" 2>&1
  note "corpus $out: $(ls dev/fitcorpus/cases | wc -l) case files; $(tail -1 "$out/logs/bind.log")"
}
for ph in ${*:-corpus caught accept}; do
  note "phase $ph start"
  case "$ph" in
    corpus)
      all=$(ls dev/fitcorpus/cases | sed 's/[.]R$//')
      ctl=$(ls dev/fitcorpus/cases | grep '^c-' | sed 's/[.]R$//')
      note "cases: all $(echo "$all" | wc -l), CONTROL $(echo "$ctl" | wc -l)"
      corpus_run "$NEW" $C/r30 $all
      corpus_run "$OLD" $C/r29ctl $ctl
      "$RS" dev/rel089-corpus-score.R $C/r30 $C/r29ctl > $L/corpus-score.txt 2>&1
      grep -E '^silent|^cases with|^\[JOIN\] silent|^controls warned|^worse|^3020|^\[JOIN\] 151' \
        $L/corpus-score.txt >> $L/chainb.txt;;
    caught)
      "$RS" dev/rel089-caught.R "$NEW" $L/caught-r30.tsv > $L/caught-r30.txt 2>&1
      note "caught exit $?";;
    accept)
      "$RS" $K/sedrop-sedrop-repro-r2.R "$NEW" > $K/out/r2-r30.txt 2>&1
      "$RS" $K/sedrop-sedrop-repro-r2.R "$OLD" > $K/out/r2-r29.txt 2>&1
      grep -h 'R2 boundary beside' $K/out/r2-r30.txt $K/out/r2-r29.txt >> $L/chainb.txt
      HMMST_LIB=$NEW "$RS" $K/hmmst-hmmst-repro-hmm.R > $K/out/r3-r30.txt 2>&1
      note "r3 exit $?"
      "$RS" $K/cert-cert-prec.R "$NEW" r30 > $K/out/prec-r30.txt 2>&1
      note "prec exit $?"
      NESTQ_LIB=$NEW "$RS" $K/nestq-nestq-dstarts-nest.R > $K/out/nestq/nestq-dstarts-lane.log 2>&1
      note "dstarts-nest exit $?"
      "$RS" $K/nestq-nestq-acc.R $K/out/nestq > $K/out/nestq-acc.txt 2>&1
      grep -h '^ACCEPT' $K/out/nestq-acc.txt >> $L/chainb.txt;;
    *) note "unknown phase $ph";;
  esac
  note "phase $ph end"
done
note END
echo "CHAINB END $(date '+%F %T')"
