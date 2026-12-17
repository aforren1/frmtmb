#!/usr/bin/env bash
# The recorded survey of the 0.90.0 release. First the compat frames of
# rellib-r31 (0.89.1) and of this build, and their diff (frm_compat() rows
# that moved this round), then every pair with RECORD=1, one pair at a
# time: each pair runs a live-row child, so it holds 2 R processes, which
# leaves one for the work beside it. Adapted from dev/rel089-survey.sh.
#
#   bash dev/rel090-survey.sh [frames|survey|all]
set -u
. C:/Users/adf44/source/r/frmtmb-wt-r90merge/dev/rel090-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-r90merge || exit 1
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
L=C:/Users/adf44/source/r
G=dev/rel090-log
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
case "${1:-all}" in
  frames|all)
    "$RS" dev/equiv-dump-compat.R "$L/rellib-r31" $G/frame-r31 > $G/frame-r31.txt 2>&1
    "$RS" dev/equiv-dump-compat.R "$L/rellib-r32" $G/frame-r32 > $G/frame-r32.txt 2>&1
    "$RS" dev/compat-frame-diff.R $G/frame-r31/compat.tsv $G/frame-r32/compat.tsv \
      > $G/frame-diff-r25-r26.txt 2>&1
    echo "FRAMES END";;
esac
case "${1:-all}" in
  survey|all)
    rm -rf dev/rel090-equiv-out
    FRMTMB_EQUIV_LIB="$L/rellib-r32;$L/rellib-r31" RECORD=1 bash dev/equiv-run.sh 1 dev/rel090-equiv-out \
      > $G/survey.txt 2>&1
    echo "SURVEY END $?" >> $G/survey.txt;;
esac
