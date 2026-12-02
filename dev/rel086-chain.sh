#!/usr/bin/env bash
# The 0.86.0 consolidation's runs on rellib-r25, in phases that keep at
# most TWO R processes at once, so that the lanes' key tables can run
# beside them in a third:
#   0. the focus tier (dev/rel086-focus.sh): the changed and merge-step
#      test files on rellib-r25, then on rellib-r24 (2);
#   1. every file plain, one per process (2);
#   2. every file with every gate on (2);
#   3. the ported brms suite: bin 1 (2 at once), the ledger, gen and
#      guards, bin 2 (1), then the docs check (1);
#   4. the compat frames and the recorded survey (2: one pair at a time);
#   6. the translator audit (2);
#   7. R CMD check --as-cran of frmtmb (no extension changed), a check
#      and its test process;
#   8. OpenBLAS 0.3.26 and 0.3.32 with LAPACK, CORETYPE Haswell and unset (2);
#   9. the 27 one-session runs, plain (2);
#  10. the 27 one-session runs, every gate on (2).
# There is no phase 5 (floors): no extension's DESCRIPTION changed.
# Job lists of phases 1 and 2 are built by dev/ciharden-scan.sh from the
# tree's directories when the phase starts. Progress lines go to
# dev/rel086-log/chain.txt ("CHAIN phase <n> end"). Adapted from
# dev/rel085-chain.sh.
#
#   bash dev/rel086-chain.sh [phase ...]
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel086/dev/rel086-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel086 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r25
L=dev/rel086-log
note() { echo "$(date '+%F %T') CHAIN $*" >> $L/chain.txt; }
for ph in ${*:-0 1 2 3 4 6 7 8 9 10}; do
  note "phase $ph start"
  case "$ph" in
    0) bash dev/rel086-focus.sh > $L/focus-run.txt 2>&1;;
    1) bash dev/rel086-verify.sh plain 2;;
    2) bash dev/rel086-verify.sh ref 2;;
    3)
      { REC_JOBS=2 bash dev/rel086-ledger.sh bin1; bash dev/rel086-ledger.sh ledger
        bash dev/rel086-ledger.sh gen; bash dev/rel086-bin2.sh; } > $L/ledger-run.txt 2>&1
      bash dev/rel086-docs-check.sh > $L/docs-check.txt 2>&1;;
    4) bash dev/rel086-survey.sh all > $L/survey-run.txt 2>&1;;
    6) bash dev/rel086-audit.sh > $L/audit.txt 2>&1;;
    7) bash dev/rel086-check.sh frmtmb > $L/check.txt 2>&1;;
    8) OB_N=2 bash dev/rel086-ob.sh > $L/ob.txt 2>&1;;
    9)
      NOT_CRAN=true bash dev/release/run-sessions.sh rel0.86.0 2 > $L/sessions-plain.txt 2>&1
      bash dev/rel086-sessions-sum.sh rel0.86.0 > $L/sessions-rel0.86.0-sum.txt 2>&1;;
    10)
      NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true FRMTMB_DRMTMB_FIT_TESTS=true FRMTMB_FUZZ=true \
        FRMTMB_SCALE_TESTS=true bash dev/release/run-sessions.sh rel0.86.0g 2 > $L/sessions-gated.txt 2>&1
      bash dev/rel086-sessions-sum.sh rel0.86.0g > $L/sessions-rel0.86.0g-sum.txt 2>&1;;
    *) note "unknown phase $ph";;
  esac
  note "phase $ph end"
done
note END
echo "CHAIN DRIVER END $(date "+%F %T")"
