#!/usr/bin/env bash
# After chain phase 3: bin 2 stopped on three stale manual rows
# (brmsfit-methods:136, 140, 142 in frmtmb), which lane parity3 deleted
# from dev/brmsport-bin2-verdicts-manual.tsv but which
# dev/brmsport-bin2-verdicts-2t.R writes again; they are removed there
# too. This reruns bin 2, then the regenerated bin-1 file
# test-brms-suite-methods.R with every gate on, then both ledger diffs.
# One R process at a time. Final line "LEDGER FIX END".
#   nohup bash dev/rel085-ledger-fix.sh > dev/rel085-log/ledger-fix.txt 2>&1 &
cd C:/Users/adf44/source/r/frmtmb-wt-rel085 || exit 1
. dev/rel085-env.sh
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r24
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
bash dev/rel085-bin2.sh > dev/rel085-log/bin2-2.txt 2>&1
tail -12 dev/rel085-log/bin2-2.txt
echo "frmtmb tests/testthat/test-brms-suite-methods.R" > dev/rel085-log/methods.jobs
bash dev/ciharden-scan.sh r085-methods ref base 1 dev/rel085-log/methods.jobs
cat dev/ciharden-log/r085-methods.sum
"$RS" dev/rel085-ledger-diff.R > dev/rel085-log/ledger-diff.txt 2>&1
cat dev/rel085-log/ledger-diff.txt
"$RS" dev/rel085-bin2-diff.R > dev/rel085-log/bin2-diff.txt 2>&1
cat dev/rel085-log/bin2-diff.txt
echo "LEDGER FIX END $(date '+%F %T')"
