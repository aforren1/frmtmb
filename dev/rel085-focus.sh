#!/usr/bin/env bash
# The focus tier (the round's changed test files on rellib-r24, every
# gate on) and the same files on rellib-r23 (the new tests seen to fail
# before), 2 R processes at once. Final line "FOCUS END".
#   nohup bash dev/rel085-focus.sh > dev/rel085-log/focus-run.txt 2>&1 &
cd C:/Users/adf44/source/r/frmtmb-wt-rel085 || exit 1
bash dev/rel085-verify.sh focus 2
echo "focus: $(tail -1 dev/ciharden-log/r085-focus.sum)"
bash dev/rel085-verify.sh base 2
echo "base: $(tail -1 dev/ciharden-log/r085-focus-r23.sum)"
echo "FOCUS END $(date '+%F %T')"
