#!/usr/bin/env bash
# The ported brms suite (brms 2.24.0, classified at 0.87.0), regenerated
# once on the merged build of 0.90.0, in the order the port tooling's owner gave
# (dev/brmsport-bin2-all.sh's header): bin 1's records, ledger, gen and
# guards first, then bin 2 whole (survey, gen, record, verdicts, ledger,
# gen, tier), which reads the regenerated bin-1 ledger. The ledgers of
# HEAD and of the merged lanes are kept in dev/rel090-log/ for the row
# diff. Adapted from dev/rel089-ledger.sh; no classification or
# re-keying (the release of brms is the same).
#
#   bash dev/rel090-ledger.sh
set -u
. C:/Users/adf44/source/r/frmtmb-wt-r90merge/dev/rel090-env.sh
cd "${REL090_ROOT:-C:/Users/adf44/source/r/frmtmb-wt-r90merge}" || exit 1
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
L=dev/rel090-log
mkdir -p $L
export FRMTMB_PORT_LIB="${FRMTMB_PORT_LIB:-C:/Users/adf44/source/r/rellib-r32}"
export FRMTMB_PORT_EXTENSIONS=all
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
echo "FRMTMB_PORT_LIB=$FRMTMB_PORT_LIB"
for f in brmsport-ledger.tsv brmsport-bin2-ledger.tsv; do
  b=$L/${f%.tsv}-before.tsv
  [ -f $b ] || git show HEAD:dev/$f | tr -d '\r' > $b
  c=$L/${f%.tsv}-lanes.tsv
  [ -f $c ] || tr -d '\r' < dev/$f > $c
done
REC_JOBS=${REC_JOBS:-2} bash dev/rel090-record.sh brmsformula brmsterms families \
  helper-copy methods brm brmsfit-helpers > $L/record-a.txt 2>&1
REC_JOBS=${REC_JOBS:-2} bash dev/rel090-record.sh data-helpers emmeans priors \
  standata > $L/record-b.txt 2>&1
echo "bin1 records: $(cat $L/record-a.txt $L/record-b.txt | grep -c '^RESULT')"
"$RS" dev/brmsport-ledger.R > $L/ledger-1.txt 2>&1; e=$?
echo "bin1 ledger exit $e"; tail -3 $L/ledger-1.txt | cut -c1-200
[ $e -eq 0 ] || { echo "LEDGER STOPPED"; exit 1; }
"$RS" dev/brmsport-gen.R > $L/gen.txt 2>&1; echo "gen exit $?"
"$RS" dev/brmsport-guards.R > $L/guards.txt 2>&1; echo "guards exit $?"
tail -1 $L/guards.txt | cut -c1-200
sh dev/brmsport-bin2-all.sh > $L/bin2-all.txt 2>&1; e=$?
echo "bin2-all exit $e"; tail -10 $L/bin2-all.txt
echo "LEDGER END"
