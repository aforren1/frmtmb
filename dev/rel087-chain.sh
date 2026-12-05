#!/usr/bin/env bash
# The 0.87.0 consolidation's runs on rellib-r26, in phases that keep at
# most TWO R processes at once, so that the lanes' key tables can run
# beside them in a third. brms 2.24.0 and mice 3.20.0 come from uplib-r87
# in every phase (the user library holds brms 2.23.0 and mice 3.19.0):
#   0. the focus tier (dev/rel087-log/focus.jobs) on rellib-r26, then on
#      rellib-r25 (the new tests seen to fail before) (2);
#   1. every file plain, one per process (2);
#   2. every file with every gate on (2);
#   3. the ported brms suite (dev/rel087-ledger.sh, dev/rel087-bin2.sh),
#      then the docs check (run by hand at 0.87.0, not in this chain's
#      default phases: the port's ids need re-keying first);
#   4. the compat frames and the recorded survey (2);
#   6. the translator audit (2);
#   7. R CMD check --as-cran of frmtmb and of the five extensions that
#      changed (eam, latent, sample, spatial, survival), a check and its
#      test process;
#   8. OpenBLAS 0.3.26 and 0.3.32 with LAPACK, CORETYPE Haswell and unset (2);
#   9. the 27 one-session runs, plain (2);
#  10. the 27 one-session runs, every gate on (2).
# Job lists of phases 1 and 2 are built by dev/ciharden-scan.sh from the
# tree's directories when the phase starts. Progress lines go to
# dev/rel087-log/chain.txt ("CHAIN phase <n> end"). Adapted from
# dev/rel086-chain.sh.
#
#   bash dev/rel087-chain.sh [phase ...]
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel087 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r26
export FRMTMB_RELLIB=C:/Users/adf44/source/r/uplib-r87
L=dev/rel087-log
note() { echo "$(date '+%F %T') CHAIN $*" >> $L/chain.txt; }
for ph in ${*:-0 1 2 7 8 9 10}; do
  note "phase $ph start"
  case "$ph" in
    0)
      bash dev/rel087-verify.sh focus 2
      echo "focus: $(tail -1 dev/ciharden-log/r087-focus.sum)" >> $L/chain.txt
      bash dev/rel087-verify.sh base 2
      echo "base: $(tail -1 dev/ciharden-log/r087-focus-r25.sum)" >> $L/chain.txt;;
    1) bash dev/rel087-verify.sh plain 2;;
    2) bash dev/rel087-verify.sh ref 2;;
    3)
      { REC_JOBS=2 bash dev/rel087-ledger.sh all; bash dev/rel087-bin2.sh all; } > $L/ledger-run.txt 2>&1
      bash dev/rel087-docs-check.sh > $L/docs-check.txt 2>&1;;
    4) bash dev/rel087-survey.sh all > $L/survey-run.txt 2>&1;;
    6) bash dev/rel087-audit.sh > $L/audit.txt 2>&1;;
    7) bash dev/rel087-check.sh frmtmb frmtmb.eam frmtmb.latent frmtmb.sample \
         frmtmb.spatial frmtmb.survival > $L/check.txt 2>&1;;
    8) OB_N=2 bash dev/rel087-ob.sh > $L/ob.txt 2>&1;;
    9)
      NOT_CRAN=true bash dev/release/run-sessions.sh rel0.87.0 2 > $L/sessions-plain.txt 2>&1
      bash dev/rel087-sessions-sum.sh rel0.87.0 > $L/sessions-rel0.87.0-sum.txt 2>&1;;
    10)
      NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true FRMTMB_DRMTMB_FIT_TESTS=true FRMTMB_FUZZ=true \
        FRMTMB_SCALE_TESTS=true bash dev/release/run-sessions.sh rel0.87.0g 2 > $L/sessions-gated.txt 2>&1
      bash dev/rel087-sessions-sum.sh rel0.87.0g > $L/sessions-rel0.87.0g-sum.txt 2>&1;;
    *) note "unknown phase $ph";;
  esac
  note "phase $ph end"
done
note END
echo "CHAIN DRIVER END $(date "+%F %T")"
