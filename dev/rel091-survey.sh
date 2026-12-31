#!/usr/bin/env bash
# The recorded survey of the 0.91.0 release. First the compat frames of
# rellib-r32 (0.90.0) and of this build, and their diff (frm_compat() rows
# that moved this round), then every pair with RECORD=1, one pair at a
# time: each pair runs a live-row child, so it holds 2 R processes, which
# leaves one for the work beside it. Adapted from dev/rel090-survey.sh.
#
#   bash dev/rel091-survey.sh [frames|survey|all]
set -u
. C:/Users/adf44/source/r/frmtmb/dev/rel091-env.sh
cd C:/Users/adf44/source/r/frmtmb || exit 1
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
L=C:/Users/adf44/source/r
G=dev/rel091-log
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
case "${1:-all}" in
  frames|all)
    "$RS" dev/equiv-dump-compat.R "$L/rellib-r32" $G/frame-r32 > $G/frame-r32.txt 2>&1
    "$RS" dev/equiv-dump-compat.R "$L/rellib-r33" $G/frame-r33 > $G/frame-r33.txt 2>&1
    "$RS" dev/compat-frame-diff.R $G/frame-r32/compat.tsv $G/frame-r33/compat.tsv \
      > $G/frame-diff-r25-r26.txt 2>&1
    echo "FRAMES END";;
esac
case "${1:-all}" in
  survey|all)
    rm -rf dev/rel091-equiv-out
    FRMTMB_EQUIV_LIB="$L/rellib-r33;$L/rellib-r32" RECORD=1 bash dev/equiv-run.sh ${SURVEY_N:-8} dev/rel091-equiv-out \
      > $G/survey.txt 2>&1
    echo "SURVEY END $?" >> $G/survey.txt;;
esac
