#!/usr/bin/env bash
# The [JOIN] sample of the fit corpus on the merged build of 0.90.0
# (rellib-r32), one R process at a time, beside the two of
# dev/rel090-verify.sh or dev/rel090-chain.sh. DEFECT draws 0 to 4, every
# CONTROL and NOREPRO case at draw 0, over all 254 cases of the merged
# corpus. The corpus is a copy in dev/rel090-out/corpus (gitignored) with
# lane startchk's run.R, which adds the start check's evidence columns.
# The before arm is lane startchk's join-base (rellib-r31, its 199 cases)
# plus the 55 cases round R2 added, run here on rellib-r31.
#   1. join-r32: the merged build, all 254 cases
#   2. join-r31new: rellib-r31 on the 55 new cases; join-base binds both
#   3. scores: all cases against join-base; the 199 cases against
#      startchk's join-base and join-m8 (draw by draw)
# Progress lines go to dev/rel090-log/chainb.txt; the last is "CHAINB END".
#   bash dev/rel090-chainb.sh [join|base|score ...]
set -u
. C:/Users/adf44/source/r/frmtmb-wt-r90merge/dev/rel090-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-r90merge || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
O=dev/rel090-out
C=$O/corpus
SC=C:/Users/adf44/source/r/frmtmb-wt-startchk/dev/startchk-out
L=dev/rel090-log
R="bash dev/fitcorpus/rscript.sh"
note() { echo "$(date '+%F %T') CHAINB $*" >> $L/chainb.txt; }
runarm() {  # <lib> <dir> <ids file>
  local lib="$1" J="$2" ids="$3"
  rm -rf "$J"; mkdir -p "$J/logs"
  grep '^d-' "$ids" | FC_MAX_DRAWS=5 xargs -P 1 -I{} bash -c \
    'bash dev/fitcorpus/rscript.sh dev/rel090-out/corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$lib" "$J"
  grep -v '^d-' "$ids" | FC_MAX_DRAWS=1 xargs -P 1 -I{} bash -c \
    'bash dev/fitcorpus/rscript.sh dev/rel090-out/corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$lib" "$J"
  $R $C/bind.R "$J" > "$J/logs/bind.log" 2>&1
  note "$(basename "$J"): $(tail -n 1 "$J/logs/bind.log")"
}
ls $C/cases | sed 's/\.R$//' | sort > $L/join-ids-all.txt
cut -f1 $SC/join-base/results.tsv | tail -n +2 | sort -u > $L/join-ids-199.txt
comm -23 $L/join-ids-all.txt $L/join-ids-199.txt > $L/join-ids-new.txt
for ph in ${*:-join base score}; do
  note "phase $ph start"
  case "$ph" in
    join) runarm C:/Users/adf44/source/r/rellib-r32 $O/join-r32 $L/join-ids-all.txt;;
    base)
      runarm C:/Users/adf44/source/r/rellib-r31 $O/join-r31new $L/join-ids-new.txt
      rm -rf $O/join-base; mkdir -p $O/join-base/rows $O/join-base/logs
      cp $SC/join-base/rows/*.tsv $O/join-r31new/rows/*.tsv $O/join-base/rows/
      cp $SC/join-base/logs/*.log $O/join-r31new/logs/*.log $O/join-base/logs/
      rm -f $O/join-base/logs/bind.log
      $R $C/bind.R $O/join-base > $L/join-base-bind.txt 2>&1
      note "join-base: $(tail -n 1 $L/join-base-bind.txt)";;
    score)
      $R $O/join-score.R $O/join-r32 $O/join-base none > $L/join-score-all.txt 2>&1
      $R $O/join-score.R $O/join-r32 $SC/join-base none > $L/join-score-199.txt 2>&1
      $R $O/join-score3.R $O/join-r32 $SC/join-m8 > $L/join-score3-m8.txt 2>&1
      bash $O/join-mdiff.sh $SC/join-m8 $O/join-r32 > $L/join-mdiff-m8.txt 2>&1
      $R $O/join-cap.R $O/join-r32 > $L/join-cap.txt 2>&1
      grep -h '^this build\|^rellib-r31' $L/join-score-all.txt $L/join-score-199.txt >> $L/chainb.txt
      tail -n 1 $L/join-mdiff-m8.txt >> $L/chainb.txt;;
    *) note "unknown phase $ph";;
  esac
  note "phase $ph end"
done
note END
echo "CHAINB END $(date '+%F %T')"
