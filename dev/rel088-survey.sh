#!/usr/bin/env bash
# The recorded survey of the 0.88.0 release. First the compat frames of
# rellib-r27 (0.87.1) and of this build, and their diff (frm_compat() rows
# that moved this round), then every pair with RECORD=1, one pair at a
# time: each pair runs a live-row child, so it holds 2 R processes, which
# leaves one for the work beside it. Adapted from dev/rel086-survey.sh.
#
#   bash dev/rel088-survey.sh [frames|survey|all]
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel088 || exit 1
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
L=C:/Users/adf44/source/r
G=dev/rel088-log
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
case "${1:-all}" in
  frames|all)
    "$RS" dev/equiv-dump-compat.R "$L/rellib-r27" $G/frame-r25 > $G/frame-r25.txt 2>&1
    "$RS" dev/equiv-dump-compat.R "$L/rellib-r28" $G/frame-r26 > $G/frame-r26.txt 2>&1
    "$RS" dev/compat-frame-diff.R $G/frame-r25/compat.tsv $G/frame-r26/compat.tsv \
      > $G/frame-diff-r25-r26.txt 2>&1
    echo "FRAMES END";;
esac
case "${1:-all}" in
  survey|all)
    rm -rf dev/rel088-equiv-out
    FRMTMB_EQUIV_LIB="$L/rellib-r28;$L/rellib-r27" RECORD=1 bash dev/equiv-run.sh 1 dev/rel088-equiv-out \
      > $G/survey.txt 2>&1
    echo "SURVEY END $?" >> $G/survey.txt;;
esac
