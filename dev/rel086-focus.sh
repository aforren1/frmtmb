#!/usr/bin/env bash
# The focus tier (the round's changed test files on rellib-r25, every
# gate on) and the same files on rellib-r24 (the new tests seen to fail
# before), 2 R processes at once. Final line "FOCUS END".
#   nohup bash dev/rel086-focus.sh > dev/rel086-log/focus-run.txt 2>&1 &
cd C:/Users/adf44/source/r/frmtmb-wt-rel086 || exit 1
bash dev/rel086-verify.sh focus 2
echo "focus: $(tail -1 dev/ciharden-log/r086-focus.sum)"
bash dev/rel086-verify.sh base 2
echo "base: $(tail -1 dev/ciharden-log/r086-focus-r24.sum)"
echo "FOCUS END $(date '+%F %T')"
