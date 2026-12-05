#!/usr/bin/env bash
# Bin 2 of the ported brms suite on the release build, against brms
# 2.24.0, after dev/rel087-ledger.sh has regenerated bin 1 (the bin-2
# ledger composes with bin 1's). As dev/rel086-bin2.sh: one R process
# at a time; it writes only under dev/ (R CMD build ignores ^dev$); the
# bin-2 files the pipeline regenerates are copied first so a moved
# hand-written row shows in the diff.
#
#   bash dev/rel087-bin2.sh [all|post] > dev/rel087-log/bin2-1.txt 2>&1
#
# all runs dev/brmsport-bin2-all.sh. post runs only its steps after the
# record (verdicts, ledger, gen, tier) on the records already there:
# the 2T verdicts are keyed by brms 2.23.0's lines, so a first run is
# expected to stop at dev/brmsport-bin2-verdicts-2t.R or at the ledger,
# and the slow survey and record need not run again once they are
# re-keyed.
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-env.sh
cd "${REL087_ROOT:-C:/Users/adf44/source/r/frmtmb-wt-rel087}" || exit 1
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
export FRMTMB_PORT_LIB="${FRMTMB_PORT_LIB:-C:/Users/adf44/source/r/rellib-r26;C:/Users/adf44/source/r/uplib-r87}"
export FRMTMB_PORT_EXTENSIONS=all
export FRMTMB_PORT_ROOT="$PWD"
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
L=dev/rel087-log
P=$L/bin2-pre
mkdir -p $L
echo "FRMTMB_PORT_LIB=$FRMTMB_PORT_LIB FRMTMB_BRMS_SUITE=${FRMTMB_BRMS_SUITE:-<default>}"
# the copies are the merged tree's, taken once: a rerun compares against
# them, not against its own output
if [ ! -d $P ]; then
  mkdir -p $P
  for f in dev/brmsport-bin2-*.tsv dev/brmsport-bin2-summary.md; do cp "$f" $P/; done
  ( cd dev/brmsport-bin2 && find . -type f | sort | xargs md5sum ) > $P/gen-md5.txt
fi
mkdir -p dev/brmsport-bin2-log
echo "bin2 start $(date +%T)"
case "${1:-all}" in
  all)
    sh dev/brmsport-bin2-all.sh; echo "bin2 exit $?";;
  post)
    (
      set -e
      "$R" dev/brmsport-bin2-verdicts-2t.R
      "$R" dev/brmsport-bin2-verdicts-2p.R
      "$R" dev/brmsport-bin2-ledger.R > dev/brmsport-bin2-log/ledger.txt 2>&1 ||
        { cat dev/brmsport-bin2-log/ledger.txt; exit 1; }
      "$R" dev/brmsport-bin2-gen.R
      sh dev/brmsport-bin2-record.sh tier
      tail -8 dev/brmsport-bin2-summary.md
    ); echo "bin2 post exit $?";;
  *) echo "unknown step $1"; exit 1;;
esac
echo "== regenerated files that moved (CR dropped)"
for f in $P/*.tsv $P/*.md; do
  b=dev/$(basename "$f")
  if ! cmp -s <(tr -d '\r' < "$f") <(tr -d '\r' < "$b"); then
    echo "MOVED $b: $(diff <(tr -d '\r' < "$f") <(tr -d '\r' < "$b") | grep -c '^[<>]') lines"
  fi
done
( cd dev/brmsport-bin2 && find . -type f | sort | xargs md5sum ) > $L/bin2-gen-md5-after.txt
echo "generated bin-2 files moved: $(diff $P/gen-md5.txt $L/bin2-gen-md5-after.txt | grep -c '^>')"
grep -h "^lib:" dev/brmsport-bin2-log/tier-*.txt | sort | uniq -c
grep -h "^pkg: brms" dev/brmsport-bin2-log/run-*.txt dev/brmsport-bin2-log/tier-*.txt 2>/dev/null | sort | uniq -c
echo "BIN2 END $(date +%T)"
