#!/usr/bin/env bash
# The recorded survey of the 0.89.0 release. First the compat frames of
# rellib-r29 (0.88.0) and of this build, and their diff (frm_compat() rows
# that moved this round), then every pair with RECORD=1, one pair at a
# time: each pair runs a live-row child, so it holds 2 R processes, which
# leaves one for the work beside it. Adapted from dev/rel088-survey.sh.
#
#   bash dev/rel089-survey.sh [frames|survey|all]
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/rel089-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
L=C:/Users/adf44/source/r
G=dev/rel089-log
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
case "${1:-all}" in
  frames|all)
    "$RS" dev/equiv-dump-compat.R "$L/rellib-r29" $G/frame-r29 > $G/frame-r29.txt 2>&1
    "$RS" dev/equiv-dump-compat.R "$L/rellib-r30" $G/frame-r30 > $G/frame-r30.txt 2>&1
    "$RS" dev/compat-frame-diff.R $G/frame-r29/compat.tsv $G/frame-r30/compat.tsv \
      > $G/frame-diff-r25-r26.txt 2>&1
    echo "FRAMES END";;
esac
case "${1:-all}" in
  survey|all)
    rm -rf dev/rel089-equiv-out
    FRMTMB_EQUIV_LIB="$L/rellib-r30;$L/rellib-r29" RECORD=1 bash dev/equiv-run.sh 1 dev/rel089-equiv-out \
      > $G/survey.txt 2>&1
    echo "SURVEY END $?" >> $G/survey.txt;;
esac
