#!/usr/bin/env bash
# The 0.89.0 consolidation's evidence runs on the merged build
# (rellib-r30), once, in phases of at most TWO R processes, so that the
# corpus and acceptance driver (dev/rel089-chainb.sh) runs beside them in a
# third. brms 2.24.0 and mice 3.20.0 come from the user library.
#   port     the ported brms suite (dev/rel089-ledger.sh): bin 1 records,
#            ledger, gen, guards, then bin 2 whole; first, because its gen
#            step can rewrite generated test files the tiers read
#   plain    every test file of core and the eight extensions, one per
#            process, NOT_CRAN only (job list built from the directories now)
#   gated    the same with every gate on
#   newbase  the test files the round adds or changes, gated, on
#            rellib-r29 (0.88.0): the new tests seen failing before
#   ob       OpenBLAS 0.3.26 and 0.3.32 with LAPACK, CORETYPE Haswell and
#            unset, on dev/rel089-log/ob.jobs
#   sess     the 27 one-session runs, plain, then every gate on
#   check    R CMD check --as-cran of frmtmb and the changed extensions
#            (latent, sample, spatial, survival)
#   docs     roxygen again, installed code against the tree, pkgdown
#            check, the sites
#   survey   the compat frames and every pair with RECORD=1, then the
#            translator audit
# Progress lines go to dev/rel089-log/chain.txt; the last is "CHAIN END".
# Adapted from dev/rel088-chain.sh.
#
#   bash dev/rel089-chain.sh [phase ...]
set -u
. C:/Users/adf44/source/r/frmtmb-wt-rel089/dev/rel089-env.sh
cd C:/Users/adf44/source/r/frmtmb-wt-rel089 || exit 1
export TMP=C:/Users/adf44/AppData/Local/Temp/2 TEMP=C:/Users/adf44/AppData/Local/Temp/2
export ROUND_BASE=C:/Users/adf44/source/r/rellib-r30
export GIT_OPTIONAL_LOCKS=0
L=dev/rel089-log
note() { echo "$(date '+%F %T') CHAIN $*" >> $L/chain.txt; }
gated() {
  NOT_CRAN=true FRMTMB_BRMS_FIT_TESTS=true FRMTMB_DRMTMB_FIT_TESTS=true \
    FRMTMB_FUZZ=true FRMTMB_SCALE_TESTS=true "$@"
}
for ph in ${*:-port plain gated newbase ob sess check docs survey}; do
  note "phase $ph start"
  case "$ph" in
    port) bash dev/rel089-ledger.sh > $L/ledger-run.txt 2>&1
          tail -14 $L/ledger-run.txt >> $L/chain.txt;;
    plain)
      echo "dirs: core $(ls tests/testthat/test-*.R | wc -l), extensions $(ls extensions/*/tests/testthat/test-*.R | wc -l)" >> $L/chain.txt
      bash dev/rel089-verify.sh plain 2
      tail -1 dev/ciharden-log/r089-plain.sum >> $L/chain.txt;;
    gated)
      bash dev/rel089-verify.sh ref 2
      tail -1 dev/ciharden-log/r089-ref.sum >> $L/chain.txt;;
    newbase)
      { git ls-files -m; git ls-files --others --exclude-standard; } | sort -u |
        grep -E '^(extensions/[^/]+/)?tests/testthat/test-[^/]*\.R$' |
        while read -r f; do
          case "$f" in extensions/*) p=$(echo "$f" | cut -d/ -f2);; *) p=frmtmb;; esac
          echo "$p $PWD/$f"
        done > $L/newbase.jobs
      echo "newbase files: $(wc -l < $L/newbase.jobs)" >> $L/chain.txt
      ROUND_BASE=C:/Users/adf44/source/r/rellib-r29 bash dev/ciharden-scan.sh r089-newbase-r29 ref base 2 $L/newbase.jobs > $L/newbase.txt 2>&1
      tail -1 dev/ciharden-log/r089-newbase-r29.sum >> $L/chain.txt;;
    ob) OB_N=2 bash dev/rel089-ob.sh > $L/ob.txt 2>&1
        grep -A1 '^== ' $L/ob.txt >> $L/chain.txt;;
    sess)
      NOT_CRAN=true bash dev/release/run-sessions.sh rel0.89.0 2 > $L/sessions-plain.txt 2>&1
      bash dev/rel089-sessions-sum.sh rel0.89.0 > $L/sessions-rel0.89.0-sum.txt 2>&1
      gated bash dev/release/run-sessions.sh rel0.89.0g 2 > $L/sessions-gated.txt 2>&1
      bash dev/rel089-sessions-sum.sh rel0.89.0g > $L/sessions-rel0.89.0g-sum.txt 2>&1;;
    check) bash dev/rel089-check.sh frmtmb frmtmb.latent frmtmb.sample frmtmb.spatial frmtmb.survival > $L/check.txt 2>&1
           cat $L/check.txt >> $L/chain.txt;;
    docs) bash dev/rel089-docs-check.sh > $L/docs-check.txt 2>&1
          tail -12 $L/docs-check.txt >> $L/chain.txt;;
    survey) bash dev/rel089-survey.sh all > $L/survey-run.txt 2>&1
            "/c/Program Files/R/R-4.6.1/bin/Rscript.exe" dev/rel089-equiv-delta.R > $L/equiv-delta.txt 2>&1
            bash dev/rel089-audit.sh > $L/audit.txt 2>&1
            tail -3 $L/survey.txt >> $L/chain.txt; tail -3 $L/audit.txt >> $L/chain.txt;;
    *) note "unknown phase $ph";;
  esac
  note "phase $ph end"
done
note END
echo "CHAIN END $(date '+%F %T')"
