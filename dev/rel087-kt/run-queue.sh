#!/usr/bin/env bash
# frmtmb 0.87.0 consolidation: the eight lanes' key tables (compois, cox,
# gpby, misc, ordbeta, ordinal, ppout, trunc of the round of 2026-12-03),
# rerun on the merged build (rellib-r26, frmtmb 0.87.0); "base", "before"
# and "old" arms read rellib-r25 (0.86.0). brms 2.24.0 comes from
# uplib-r87; the user library (brms 2.23.0) is last on every .libPaths().
# ONE R process at a time: every item runs in the foreground and the next
# starts only when it has ended. Each Rscript runs a script file, alone in
# its command. Per item: stdout and stderr to dev/rel087-kt/out/<item>.txt,
# and one line "ITEM <item> exit <code> <end time> <seconds>s" appended to
# dev/rel087-kt/out/queue.txt; the last line written is "KT END <date>".
# On this driver's stdout: the same ITEM line and the item's header lines
# (KT header, or the script's own lib/ARM line). What each item should
# show is in dev/rel087-kt/expected.md.
#
# Usage: bash dev/rel087-kt/run-queue.sh [item-or-pattern ...]
#   No argument runs every item in the order below: the required cheap
#   items (the two merge-step probes first), then the optional items, and
#   last the gpby 660-row grid (about 86 min) and its summary.
#   An argument is an item name or a quoted shell pattern ('trunc-*').
#   KT_OPT=0 skips the optional items.
#   Summary items (trunc-compare, gpby-mgsum, gpby-cost3sum) read the
#   outputs of the items before them: run those first.
# Estimated total at one process: about 3 h 15 min (expected.md).
set -u
REL=/c/Users/adf44/source/r/frmtmb-wt-rel087
cd "$REL" || exit 1
# Rtools goes at the END of PATH (Rscript under Git Bash with Rtools first
# segfaults).
. C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-env.sh
export TMP=C:/Users/adf44/AppData/Local/Temp/2
export TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/stan-cache
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
K=dev/rel087-kt
O=dev/rel087-kt/out
Q=$O/queue.txt
mkdir -p "$O/trunc" "$O/misc" "$O/ordinal"

NWANT=$#
WANT=("$@")
want() {
  [ "$NWANT" -eq 0 ] && return 0
  local p
  for p in "${WANT[@]}"; do
    # shellcheck disable=SC2254
    case "$1" in $p) return 0 ;; esac
  done
  return 1
}

# The current section: req or opt. KT_OPT=0 skips the opt items.
SECTION=req
section() { SECTION=$1; }

# run <item> <command ...>: the command alone, in the foreground.
run() {
  local item=$1
  shift
  want "$item" || return 0
  if [ "$SECTION" = opt ] && [ "${KT_OPT:-1}" = 0 ]; then return 0; fi
  local t0 t1 rc line
  t0=$(date +%s)
  echo "KT $item start $(date '+%Y-%m-%d %H:%M:%S')"
  "$@" > "$O/$item.txt" 2>&1
  rc=$?
  t1=$(date +%s)
  line="ITEM $item exit $rc $(date '+%Y-%m-%dT%H:%M:%S') $((t1 - t0))s"
  echo "$line" >> "$Q"
  echo "$line"
  grep -a -E '^(KT header|lib:|ARM |arm)' "$O/$item.txt" | head -n 3 |
    tr -d '\r' | sed "s|^|KT $item hdr: |"
  return 0
}

echo "KT START $(date '+%Y-%m-%d %H:%M:%S') args: $*" >> "$Q"

# ================================================== required, cheap items
section req

# -------------------------------------------- the merge-step probes
# compois fix 1 under trunc's window rule, run natively on the merged build
# (no injection; the copy prints the installed log_window_two()), then
# the reviewer's probe D on its own
run compois-truncrule-d env COMPOIS_ARM=after RV_ARM=after "$RS" $K/compois-compois-fix1-truncrule.R script dev/rel087-kt/compois-compois-rv-d.R
run compois-rvd-after env RV_ARM=after "$RS" $K/compois-compois-rv-d.R

# -------------------------------------------- ppout: 1e-12 parity, 40 cases
run ppout-parity-after "$RS" $K/ppout-ppout-parity.R after

# -------------------------------------------- ordinal: cauchit
# value error (Rmpfr reference)
run ordinal-fx2-cauchy "$RS" $K/ordinal-ordinal-r87-fx2-cauchy.R
# tape cost, interleaved before, lane, lane, before as the lane ran it
run ordinal-ctime-before-1 "$RS" $K/ordinal-ordinal-r87-fx-ctime.R before
run ordinal-ctime-lane-2 "$RS" $K/ordinal-ordinal-r87-fx-ctime.R lane
run ordinal-ctime-lane-3 "$RS" $K/ordinal-ordinal-r87-fx-ctime.R lane
run ordinal-ctime-before-4 "$RS" $K/ordinal-ordinal-r87-fx-ctime.R before
# fit cost, base, lane, lane, base (dev/reviews/ordinal-rv-fix2.sh)
run ordinal-cauchit-base-1 env RV_ARM=base "$RS" $K/ordinal-ordinal-rv-cauchit.R
run ordinal-cauchit-lane-2 env RV_ARM=lane "$RS" $K/ordinal-ordinal-rv-cauchit.R
run ordinal-cauchit-lane-3 env RV_ARM=lane "$RS" $K/ordinal-ordinal-rv-cauchit.R
run ordinal-cauchit-base-4 env RV_ARM=base "$RS" $K/ordinal-ordinal-rv-cauchit.R

# -------------------------------------------- misc: weight SEs, refcat = NA
# Each script sink()s its result to the <out> argument; the KT header is
# in $O/<item>.txt, the numbers in $O/misc/<item>.txt.
run misc-wse-noprior "$RS" $K/misc-misc-wse-noprior.R $O/misc/misc-wse-noprior.txt
run misc-wse-ulps "$RS" $K/misc-misc-wse-ulps.R $O/misc/misc-wse-ulps.txt
run misc-refcat-probe "$RS" $K/misc-misc-refcat-probe.R $O/misc/misc-refcat-probe.txt
run misc-refcat-probe3 "$RS" $K/misc-misc-refcat-probe3.R $O/misc/misc-refcat-probe3.txt
run misc-refcat-ulps "$RS" $K/misc-misc-refcat-ulps.R $O/misc/misc-refcat-ulps.txt
run misc-rv-refcat "$RS" $K/misc-misc-rv-refcat.R $O/misc/misc-rv-refcat.txt

# -------------------------------------------- compois: probe C, cost rows
run compois-rvc-after env RV_ARM=after "$RS" $K/compois-compois-rv-c.R
run compois-cost-before env COMPOIS_ARM=before "$RS" $K/compois-compois-fix1-cost.R
run compois-cost-after env COMPOIS_ARM=after "$RS" $K/compois-compois-fix1-cost.R

# -------------------------------------------- trunc: tail tables, #1956
run trunc-tails2-lane env TRUNC_ARM=lane "$RS" $K/trunc-trunc-tails2.R
run trunc-tails2-base env TRUNC_ARM=base "$RS" $K/trunc-trunc-tails2.R
# the sweeps write $O/trunc/sweep-<arm>.rds; the compare reads both
run trunc-sweep-lane env TRUNC_ARM=lane "$RS" $K/trunc-trunc-rv-sweep.R
run trunc-sweep-base env TRUNC_ARM=base "$RS" $K/trunc-trunc-rv-sweep.R
run trunc-compare "$RS" $K/trunc-trunc-rv-compare.R
run trunc-attack-lane env TRUNC_ARM=lane "$RS" $K/trunc-trunc-rv-attack.R
run trunc-attack-base env TRUNC_ARM=base "$RS" $K/trunc-trunc-rv-attack.R
run trunc-exact-lane env TRUNC_ARM=lane "$RS" $K/trunc-trunc-rv-exact.R

# -------------------------------------------- ordbeta: censored mixture,
# exact-proof warning cases (probes K and L)
B=$K/ordbeta-ordbeta
run ordbeta-rvc "$RS" $B-rv-c.R
run ordbeta-rvk "$RS" $B-rv-k.R
run ordbeta-rvl "$RS" $B-rv-l.R

# -------------------------------------------- cox: knot cases, refit cases
C=$K/cox-cox
run cox-basis-after "$RS" $C-probe-basis.R after
run cox-basis-before "$RS" $C-probe-basis.R before
run cox-ties2sorted-new "$RS" $C-probe-ties2-sorted.R new
run cox-ties2sorted-old "$RS" $C-probe-ties2-sorted.R old
run cox-rvties2 "$RS" $C-rv-ties2.R
run cox-rvfixties "$RS" $C-rv-fix-ties.R
run cox-rvfixrefit-after "$RS" $C-rv-fix-refit.R after
run cox-rvfixrefit-before "$RS" $C-rv-fix-refit.R before
# test_file() of frmtmb.eam's test-gddm-refit.R; the before arm fails 2 by
# design and leaves testthat's _problems/ (gitignored) beside the test
run cox-rvfixgddm-after env FRMTMB_BRMS_FIT_TESTS=true "$RS" $C-rv-fix-gddm.R after
run cox-rvfixgddm-before env FRMTMB_BRMS_FIT_TESTS=true "$RS" $C-rv-fix-gddm.R before
run cox-eamrefit-after "$RS" $C-probe-eamrefit.R after
run cox-eamrefit-before "$RS" $C-probe-eamrefit.R before

# -------------------------------------------- gpby: the H1 and M1 rows
G=$K/gpby-gpby-r87
run gpby-sanity-a "$RS" $G-mgrid.R rv byiso 4 80 0
run gpby-sanity-b "$RS" $G-mgrid.R rv pois2 4 80 0

# ======================================================== optional items
section opt

run compois-rve-after env RV_ARM=after "$RS" $K/compois-compois-rv-e.R
# the before arm ends "object 'com_poisson_probs' not found", exit 1, by design
run compois-surv-before env COMPOIS_ARM=before "$RS" $K/compois-compois-fix1-surv.R
run compois-surv-after env COMPOIS_ARM=after "$RS" $K/compois-compois-fix1-surv.R

run ppout-epred-trunc-224 "$RS" $K/ppout-ppout-epred-trunc.R 224
run ppout-r2-after "$RS" $K/ppout-ppout-r2.R after

run ordinal-atan2 "$RS" $K/ordinal-ordinal-rv-atan2.R
# writes $O/ordinal/probe-after.tsv
run ordinal-probe-after env ORD_ARM=after "$RS" $K/ordinal-ordinal-r87-probe.R
run ordinal-softmax-after env ORD_ARM=after "$RS" $K/ordinal-ordinal-r87-softmax.R

run misc-rv2-check "$RS" $K/misc-misc-rv2-check.R $O/misc/misc-rv2-check.txt
run misc-rv-fixed "$RS" $K/misc-misc-rv-fixed.R $O/misc/misc-rv-fixed.txt
run misc-optim-warn "$RS" $K/misc-misc-optim-warn.R $O/misc/misc-optim-warn.txt
# mice 3.20.0 from uplib-r87 (the 3.19.0 arm is not ported)
run misc-mice-grid2-320 "$RS" $K/misc-misc-mice-grid2.R 320 $O/misc/misc-mice-grid2-320.txt

run trunc-gevgrad-lane env TRUNC_ARM=lane "$RS" $K/trunc-trunc-gevgrad.R
run trunc-replay-lane env TRUNC_ARM=lane "$RS" $K/trunc-trunc-rv-replay.R
run trunc-zero-lane env TRUNC_ARM=lane "$RS" $K/trunc-trunc-rv-zero.R
# compiles a Stan program unless dev/stan-cache holds it
run trunc-logspace-lane env TRUNC_ARM=lane "$RS" $K/trunc-trunc-logspace.R

run ordbeta-rvm "$RS" $B-rv-m.R
# needs Rmpfr (user library)
run ordbeta-probe5 "$RS" $B-probe5.R
run ordbeta-rvi "$RS" $B-rv-i.R

# reads the lane's cached brmsfit rds READ-ONLY from frmtmb-wt-cox
run cox-loglik-after "$RS" $C-probe-loglik.R after
run cox-loglik-before "$RS" $C-probe-loglik.R before
run cox-oldruletest env FRMTMB_BRMS_FIT_TESTS=true "$RS" $C-probe-oldrule-test.R
run cox-rvbasis "$RS" $C-rv-basis.R

# gpby: the test assertion on y * (1 + 2e-15 k), both builds; the Gamma
# cost of the gp() profile start (unchanged code), then its summary
run gpby-ulp-after "$RS" $G-ulp.R after
run gpby-ulp-before "$RS" $G-ulp.R before
run gpby-cost3-gamma env GPBY_ARM=after "$RS" $G-cost3.R gamma 1:4 "c(40, 80)"
run gpby-cost3sum "$RS" $G-cost3sum.R $O/gpby-cost3-gamma.txt

# ============================================= required, long: last
section req

# gpby H2, the 660-row union grid. The lane ran two chains of R processes
# at once (dev/gpby-r87-mgrid-driver.sh); here the four parts run one at a
# time, with the same arguments. Then the summary; it reads the base
# build's logs (the reviewer's grid-g*-before.log, the lane's
# scope-g1-*.log) READ-ONLY from frmtmb-wt-gpby.
run gpby-mgrid-rv-a "$RS" $G-mgrid.R rv by3,by3u,byhn,bymix,byiso,zby 1:4 "c(40, 80)" 1
run gpby-mgrid-rv-b "$RS" $G-mgrid.R rv pois2,binby,bernby,pby3,gamby 1:4 "c(40, 80)" 1
run gpby-mgrid-lane "$RS" $G-mgrid.R lane byc,by,twoc,two,byp 1:4 "c(40, 80)" 0
run gpby-mgrid-n160 "$RS" $G-mgrid.R lane byc,twoc 1:2 160 1
run gpby-mgsum "$RS" $G-mgsum.R $O/gpby-mgrid-rv-a.txt $O/gpby-mgrid-rv-b.txt \
  $O/gpby-mgrid-lane.txt $O/gpby-mgrid-n160.txt

# cox-rvfixgddm-before fails by design, and testthat leaves _problems/
# there; R CMD build would ship it (dev/rel087-check.sh refuses a tree
# that holds one)
rm -rf extensions/frmtmb.eam/tests/testthat/_problems
echo "KT END $(date '+%Y-%m-%d %H:%M:%S')" | tee -a "$Q"
