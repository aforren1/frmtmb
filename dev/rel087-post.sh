#!/usr/bin/env bash
# The runs after the chain (main's list of 2026-12-04 evening), on the
# final tree and rellib-r26 (reinstalled after set_prior()'s change), at
# most two R processes at once, brms 2.24.0 from uplib-r87:
#   port   bin 1 priors recorded again, the ledger, gen and guards, then
#          bin 2's steps after its record (dev/rel087-bin2.sh post)
#   focus2 the test files the post-chain edits touch
#          (dev/rel087-log/focus2.jobs: the set_prior() test, codemeta,
#          the regenerated ported-suite files), plain and gated, then
#          the set_prior() test on rellib-r25 (seen to fail before)
#   ob2    focus2 under OpenBLAS 0.3.26 and 0.3.32, CORETYPE Haswell and
#          unset
#   check  R CMD check --as-cran of frmtmb and the five changed
#          extensions (the chain's phase 7 refused to build: a
#          testthat-problems.rds the key-table queue left in
#          frmtmb.eam's tests, now deleted)
#   sess   one-session runs of frmtmb and frmtmb.sample, plain and
#          gated, three orders each (the chain's ran before codemeta
#          and the generated files were final)
#   docs   dev/rel087-docs-check.sh
#   survey dev/rel087-survey.sh all (frames, then every pair, RECORD=1)
#   audit  dev/rel087-audit.sh
# Progress in dev/rel087-log/post.txt; final line "POST DRIVER END".
#   bash dev/rel087-post.sh [step ...]
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel087 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r26
export FRMTMB_RELLIB=C:/Users/adf44/source/r/uplib-r87
UP=C:/Users/adf44/source/r/uplib-r87
L=dev/rel087-log
note() { echo "$(date '+%F %T') POST $*" >> $L/post.txt; }
for st in ${*:-port focus2 ob2 check sess docs survey audit}; do
  note "$st start"
  case "$st" in
    port)
      { REC_JOBS=2 bash dev/rel087-record.sh priors
        bash dev/rel087-ledger.sh ledger; bash dev/rel087-ledger.sh gen
        bash dev/rel087-bin2.sh post; } > $L/port-post.txt 2>&1;;
    focus2)
      CIHARDEN_UNGATED=true bash dev/ciharden-scan.sh r087-focus2-plain ref "$UP" 2 $L/focus2.jobs >> $L/post.txt 2>&1
      bash dev/ciharden-scan.sh r087-focus2 ref "$UP" 2 $L/focus2.jobs >> $L/post.txt 2>&1
      grep 'test-brms-formula-priors' $L/focus2.jobs > $L/focus2-base.jobs
      ROUND_BASE=C:/Users/adf44/source/r/rellib-r25 bash dev/ciharden-scan.sh r087-focus2-r25 ref "$UP" 1 $L/focus2-base.jobs >> $L/post.txt 2>&1;;
    ob2)
      bash dev/ciharden-openblas.sh 0.3.26 lapack > $L/ob2-26-build.txt 2>&1
      bash dev/ciharden-openblas.sh 0.3.32 lapack > $L/ob2-32-build.txt 2>&1
      for v in 26 32; do
        unset OPENBLAS_CORETYPE
        bash dev/ciharden-scan.sh r087-ob2-$v ob0.3.$v-lapack-t4 "$UP" 2 $L/focus2.jobs >> $L/post.txt 2>&1
        OPENBLAS_CORETYPE=Haswell bash dev/ciharden-scan.sh r087-ob2-$v-hsw ob0.3.$v-lapack-t4 "$UP" 2 $L/focus2.jobs >> $L/post.txt 2>&1
      done
      unset OPENBLAS_CORETYPE
      rm -rf dev/ciharden-out;;
    check)
      bash dev/rel087-check.sh frmtmb frmtmb.eam frmtmb.latent frmtmb.sample \
        frmtmb.spatial frmtmb.survival > $L/check.txt 2>&1;;
    sess)
      NOT_CRAN=true bash dev/release/run-sessions.sh rel0.87.0p2 2 frmtmb frmtmb.sample > $L/sessions-p2.txt 2>&1
      NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true FRMTMB_DRMTMB_FIT_TESTS=true FRMTMB_FUZZ=true \
        FRMTMB_SCALE_TESTS=true bash dev/release/run-sessions.sh rel0.87.0g2 2 frmtmb frmtmb.sample > $L/sessions-g2.txt 2>&1;;
    docs) bash dev/rel087-docs-check.sh > $L/docs-check.txt 2>&1;;
    survey) bash dev/rel087-survey.sh all > $L/survey-run.txt 2>&1;;
    audit) bash dev/rel087-audit.sh > $L/audit.txt 2>&1;;
    *) note "unknown step $st";;
  esac
  note "$st end"
done
note END
echo "POST DRIVER END $(date '+%F %T')"
