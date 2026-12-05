#!/usr/bin/env bash
# The ported brms suite, regenerated once against brms 2.24.0's tests
# and source with brms 2.24.0 loaded (dev/brmsport-suite.R names the
# release). As dev/rel086-ledger.sh, with two steps first that a new
# release needs: the classification (its block ordinals are one
# release's) and a first gen, so bin 1 records the files of 2.24.0 and
# not 2.23.0's. Each step's log is dev/rel087-log/<step>.txt. The
# ledgers and the classification of HEAD are kept for the diffs, with
# their ids also re-keyed to 2.24.0's lines (dev/rel087-linemap.py).
#
#   bash dev/rel087-ledger.sh [classify|gen0|bin1|ledger|gen|all]
#
# The record (bin1) is the slow step; a ledger that stops on stale
# verdicts is rerun alone (ledger, then gen) on the same records.
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-env.sh
cd "${REL087_ROOT:-C:/Users/adf44/source/r/frmtmb-wt-rel087}" || exit 1
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
L=dev/rel087-log
mkdir -p $L
# brms 2.24.0 is only in the upstream library, behind the release one
export FRMTMB_PORT_LIB="${FRMTMB_PORT_LIB:-C:/Users/adf44/source/r/rellib-r26;C:/Users/adf44/source/r/uplib-r87}"
export FRMTMB_PORT_EXTENSIONS=all
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
echo "FRMTMB_PORT_LIB=$FRMTMB_PORT_LIB FRMTMB_BRMS_SUITE=${FRMTMB_BRMS_SUITE:-<default>}"
PY="uv run --no-project python -I dev/rel087-linemap.py"
MAP=$L/brms-linemap.tsv
[ -f $MAP ] || $PY map dev/brms-suite/brms/tests/testthat \
  dev/brms-suite/brms-2.24.0/brms/tests/testthat $MAP
for f in brmsport-ledger.tsv brmsport-bin2-ledger.tsv brmssuite-classified.tsv; do
  b=$L/${f%.tsv}-before.tsv
  [ -f $b ] || git show HEAD:dev/$f | tr -d '\r' > $b
done
for f in brmsport-ledger brmsport-bin2-ledger; do
  r=$L/$f-before-remap.tsv
  if [ ! -f $r ]; then
    cp $L/$f-before.tsv $r && $PY remap $MAP --apply --mark-gone $r
  fi
done
step="${1:-all}"
case "$step" in
  classify|all)
    "$RS" dev/brmssuite-classify.R > $L/classify.md 2>&1; e=$?
    echo "classify exit $e"; [ $e -eq 0 ] || exit 1;;
esac
case "$step" in
  gen0|all)
    "$RS" dev/brmsport-gen.R > $L/gen-0.txt 2>&1; e=$?
    echo "gen0 exit $e"; tail -1 $L/gen-0.txt | cut -c1-200
    [ $e -eq 0 ] || exit 1;;
esac
case "$step" in
  bin1|all)
    bash dev/rel087-record.sh brmsformula brmsterms families helper-copy methods brm brmsfit-helpers > $L/record-a.txt 2>&1
    bash dev/rel087-record.sh data-helpers emmeans priors standata > $L/record-b.txt 2>&1
    echo "bin1 done: $(cat $L/record-a.txt $L/record-b.txt | grep -c '^RESULT')";;
esac
case "$step" in
  ledger|all)
    "$RS" dev/brmsport-ledger.R > $L/ledger-1.txt 2>&1; e=$?
    echo "ledger exit $e"
    tail -3 $L/ledger-1.txt | cut -c1-200
    # gen from a ledger that stopped would carry the stale verdicts
    [ $e -eq 0 ] || exit 1;;
esac
case "$step" in
  gen|all)
    "$RS" dev/brmsport-gen.R > $L/gen.txt 2>&1; echo "gen exit $?"
    "$RS" dev/brmsport-guards.R > $L/guards.txt 2>&1; echo "guards exit $?"
    tail -1 $L/guards.txt | cut -c1-200
    # bin 2 itself: dev/rel087-bin2.sh, which copies the bin-2 files first;;
esac
echo "LEDGER STEP END"
