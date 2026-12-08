#!/usr/bin/env bash
# frmtmb 0.88.0 consolidation: the key tables of the round of 2026-12-05
# (aldglobal2, compoisk, gpdraw, gpjoint, nlpole2, parity4, seremeas,
# silent3, slopes2), rerun on the merged build. Every "after", "lane",
# "lib" and "new" arm reads .libPaths(c(rellib-r28, user library)):
# frmtmb 0.88.0, all ten lanes. Every "base", "before" and "old" arm reads
# .libPaths(c(rellib-r27, user library)): frmtmb 0.87.1. brms 2.24.0 and
# mice 3.20.0 come from the user library. There is no uplib.
# Not here: port224's ledger count (run separately), silent3's alias
# sweep and seremeas's rv-2 (already run, outputs in out/).
# ONE R process at a time: every item runs in the foreground and the next
# starts only when it has ended. Each Rscript runs a script file, alone in
# its command. Per item: stdout and stderr to dev/rel088-kt/out/<item>.txt,
# and one line "ITEM <item> exit <code> <end time> <seconds>s" appended to
# dev/rel088-kt/out/queue.txt; the last line written is "KT END <date>".
# On this driver's stdout: the same ITEM line and the item's header lines
# (the script's own lib:, ARM or arm line). What each item should show is
# in dev/rel088-kt/expected.md.
#
# Usage: bash dev/rel088-kt/run-queue.sh [item-or-pattern ...]
#   No argument runs every item in the order below: the required cheap
#   items, then the optional items, then the required long items
#   (compoisk's cost table, parity4's CDF rows, slopes2's short counts and
#   cost, nlpole2's survey, gpjoint's grid; about 2 h 40 min together).
#   An argument is an item name or a quoted shell pattern ('gpdraw-*').
#   KT_OPT=0 skips the optional items.
#   Summary items (compoisk-acc2, compoisk-costtab, slopes2-mssum-*,
#   slopes2-mscostsum, nlpole2-accsum, gpjoint-sum*, gpjoint-check*) read
#   the outputs of the items before them: run those first.
# Read-only inputs in lane trees (gitignored there): gpjoint's
# gp-start-base.R, rows-*.txt and grid-base-*.log; compoisk's ref.rds;
# gpdraw's alloc-after.rds; parity4's fsce-brms.rds.
# Estimated total at one process: about 4 h 10 min with the optional
# items, about 3 h 25 min with KT_OPT=0 (expected.md).
set -u
REL=/c/Users/adf44/source/r/frmtmb-wt-rel088
cd "$REL" || exit 1
# Rtools goes at the END of PATH (Rscript under Git Bash with Rtools first
# segfaults).
. C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-env.sh
export TMP=C:/Users/adf44/AppData/Local/Temp/2
export TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/stan-cache
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
K=dev/rel088-kt
O=dev/rel088-kt/out
Q=$O/queue.txt
mkdir -p "$O/gpdraw" "$O/compoisk" "$O/parity4" "$O/slopes2" "$O/nlpole2"
# lane-tree inputs, read only
GJ=C:/Users/adf44/source/r/frmtmb-wt-gpjoint/dev/gpjoint-out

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
skip_opt() { [ "$SECTION" = opt ] && [ "${KT_OPT:-1}" = 0 ]; }

# run <item> <command ...>: the command alone, in the foreground.
run() {
  local item=$1
  shift
  want "$item" || return 0
  skip_opt && return 0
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

# fresh <item> <file>: remove a file the item appends to, if it runs.
fresh() {
  want "$1" || return 0
  skip_opt && return 0
  rm -f "$2"
}

echo "KT START $(date '+%Y-%m-%d %H:%M:%S') args: $*" >> "$Q"

# ================================================== required, cheap items
section req

# -------------------------------------------- silent3: marginaleffects
# refuses rows whose mean is infinite (user decision of 2026-12-06)
run silent3-me-refuse-after "$RS" $K/silent3-silent3-me-refuse.R after
run silent3-me-refuse-before "$RS" $K/silent3-silent3-me-refuse.R before

# -------------------------------------------- parity4: bf() replacement
# messages, brms 2.24.0 against frmtmb (reads the lane's brms fit
# fsce-brms.rds READ-ONLY from frmtmb-wt-parity4)
run parity4-rv-brms-lane "$RS" $K/parity4-parity4-rv-brms.R lane

# -------------------------------------------- seremeas: 20-draw invariance,
# tau_raw_1 against Richardson, the centered year design
S=$K/seremeas-seremeas
run seremeas-small2-K2g0-s1 "$RS" $S-small2.R lane 2 0 1 0:19
run seremeas-small2-K2g1-s2 "$RS" $S-small2.R lane 2 1 2 0:19
run seremeas-small2-K3g0-s3 "$RS" $S-small2.R lane 3 0 3 0:19
run seremeas-small2-K3g1-s1 "$RS" $S-small2.R lane 3 1 1 0:19
run seremeas-inv-K3g1d7s1 "$RS" $S-guards-inv.R lane 3 1 7 1 0:19
run seremeas-inv-K2g1d7s2 "$RS" $S-guards-inv.R lane 2 1 7 2 0:19
run seremeas-inv-K4g0d6s1 "$RS" $S-guards-inv.R lane 4 0 6 1 0:19
run seremeas-rv6-K4-s1 "$RS" $S-rv-6.R lane 1 0:19
run seremeas-rv6-K4-s2 "$RS" $S-rv-6.R lane 2 0:19
run seremeas-g1-lane-yr "$RS" $S-guards-g1.R lane yr 1 0:19
run seremeas-g1-base-yr "$RS" $S-guards-g1.R base yr 1 0:19

# -------------------------------------------- gpdraw: sd ratios on every
# route, the per-draw allocation and time
G=$K/gpdraw-gpdraw
run gpdraw-renA-d1 "$RS" $G-rv-renA.R lane d1 4000
run gpdraw-renA-d2 "$RS" $G-rv-renA.R lane d2 4000
run gpdraw-closed-d1 "$RS" $G-rv-closed.R lane d1 4000
run gpdraw-closed-d2 "$RS" $G-rv-closed.R lane d2 4000
# writes $O/gpdraw/alloc-merged.rds; compares its 5 draws bitwise with the
# lane's alloc-after.rds, read READ-ONLY from frmtmb-wt-gpdraw
run gpdraw-alloc-merged "$RS" $G-alloc.R merged 500 after
run gpdraw-time-500 "$RS" $G-rv-time.R lane 500 50

# -------------------------------------------- aldglobal2: the skewed set,
# the refused attempts' times
A=$K/aldglobal2-aldglobal2
run aldglobal2-skewtab-lane "$RS" $A-skewtab.R lane gauss,exp,lnorm,t3,zout,chisq 1:8
run aldglobal2-skewtab-base "$RS" $A-skewtab.R base gauss,exp,lnorm,t3,zout,chisq 1:8
run aldglobal2-refusetime-lane "$RS" $A-refusetime.R lane
run aldglobal2-edge-E1n20000-lane "$RS" $A-rv-edge.R lane E1n20000

# -------------------------------------------- compoisk: accuracy against
# Rmpfr. acc writes $O/compoisk/acc-<arm>.rds and reads the reference
# ref.rds READ-ONLY from frmtmb-wt-compoisk; acc2 reads both rds files.
C=$K/compoisk-compoisk
run compoisk-acc-after env COMPOISK_ARM=after "$RS" $C-acc.R
run compoisk-acc-before env COMPOISK_ARM=before "$RS" $C-acc.R
run compoisk-acc2 "$RS" $C-acc2.R

# -------------------------------------------- nlpole2: the sinh and ebound
# rows of the review
N=$K/nlpole2-nlpole2
run nlpole2-sinh-after env RV_ARM=after "$RS" $N-rv-sinh.R
run nlpole2-sinh-before env RV_ARM=before "$RS" $N-rv-sinh.R
run nlpole2-ebound-after env RV_ARM=after "$RS" $N-rv-ebound.R
run nlpole2-ebound-before env RV_ARM=before "$RS" $N-rv-ebound.R

# ======================================================== optional items
section opt

run gpdraw-renA3-d2 "$RS" $G-rv-renA3.R lane d2 2000
run gpdraw-newlev-d1 "$RS" $G-newlev.R lane d1 4000
run gpdraw-newlev-d2 "$RS" $G-newlev.R lane d2 4000
run gpdraw-pois-ess-60 "$RS" $G-rv-pois-ess.R lane 60 8000 3000000
# about 22 min
run gpdraw-pois-ess-200 "$RS" $G-rv-pois-ess.R lane 200 8000 3000000

# gpjoint: the H1 rows (sources lines 38 to 105 of
# dev/reviews/gpjoint-rv-prof3.R), and the bootstrap cost (arm "old" is
# 0.87.1's refit() injected into the merged build, as the lane ran it)
run gpjoint-confirm-lane "$RS" $K/gpjoint-gpjoint-rv-confirm.R lane gx005:multi:60:12,gx01:multi:60:18,gbylow:multi:80:13
run gpjoint-boot "$RS" $K/gpjoint-gpjoint-rv-boot.R 10 2

# nlpole2: the acceptance rows (sum the first with dev/nlpole2-sum.sh)
run nlpole2-acc20 "$RS" $N-repro.R expb,hill,logb 1:20
run nlpole2-past "$RS" $N-other.R past 9001:9020
run nlpole2-two "$RS" $N-other.R two,sq 1:20
run nlpole2-ulp "$RS" $N-ulp.R

# compoisk: one broad row's time and memory
run compoisk-mem env COMPOISK_ARM=after "$RS" $C-mem.R

# parity4: the base arm of the bf() comparison; the censored mixture; the
# blend (reads lines of dev/reviews/parity4-rv-cdf.R); brms's own side
# (loads brms only, no frmtmb)
run parity4-rv-brms-base "$RS" $K/parity4-parity4-rv-brms.R base
run parity4-rv-osa-lane "$RS" $K/parity4-parity4-rv-osa.R lane
run parity4-rv-blend "$RS" $K/parity4-parity4-rv-blend.R
run parity4-brmsbf "$RS" $K/parity4-parity4-brmsbf.R
run parity4-brmsbf2 "$RS" $K/parity4-parity4-brmsbf2.R

# seremeas: the twin of the year design
run seremeas-g1-lane-twin "$RS" $S-guards-g1.R lane twin 1 0:19

# ============================================= required, long: last
section req

# -------------------------------------------- compoisk: the interleaved
# cost table. As dev/compoisk-cost-driver.sh, each case's arms back to
# back (before, then after), queue a then queue b, but one process at a
# time. compoisk-costtab first collects each item's COST line into
# $O/compoisk/cost2-a.txt and cost2-b.txt, in this order, as the lane's
# driver did.
cost_each() { # callback: queue case family form
  local f form
  for f in com_poisson compois; do
    for form in plain cens re; do "$1" a 20 $f $form; done
    "$1" a lap150 $f plain
    "$1" a obs500 $f re
  done
  for f in com_poisson compois; do
    for form in plain cens re; do "$1" b 3000 $f $form; done
    "$1" b obs1500 $f re
  done
}
cost_run() {
  local arm
  for arm in before after; do
    run compoisk-cost-$1-$2-$3-$4-$arm env COMPOISK_ARM=$arm "$RS" $C-cost2.R "$2" "$3" "$4"
  done
}
cost_collect() {
  local arm it
  for arm in before after; do
    it=$O/compoisk-cost-$1-$2-$3-$4-$arm.txt
    grep -a "^COST" "$it" >> "$O/compoisk/cost2-$1.txt" 2>/dev/null ||
      echo "COST $arm FAILED $2 $3 $4: $(tail -n 2 "$it" 2>/dev/null | tr '\n' ' ')" >> "$O/compoisk/cost2-$1.txt"
  done
}
cost_each cost_run
if want compoisk-costtab; then
  rm -f "$O/compoisk/cost2-a.txt" "$O/compoisk/cost2-b.txt"
  cost_each cost_collect
fi
run compoisk-costtab "$RS" $C-costtab.R

# -------------------------------------------- parity4: xbeta and zoib CDF
# rows against the multiple-precision reference (about 30 min; writes
# $O/parity4/cdf-xbeta*.rds)
run parity4-rv-cdf "$RS" $K/parity4-parity4-rv-cdf.R

# -------------------------------------------- slopes2: the default against
# the best of four fits (sweep 240, lane designs 120), then the cost of
# its starts. The lane ran both arms at once; here one at a time.
SL=$O/slopes2
fresh slopes2-ms-sweep-base $SL/ms-sweep-base.tsv
run slopes2-ms-sweep-base "$RS" $K/slopes2-slopes2-ms.R base $SL/ms-sweep-base.tsv sweep 1:20
fresh slopes2-ms-sweep-lib $SL/ms-sweep-lib.tsv
run slopes2-ms-sweep-lib "$RS" $K/slopes2-slopes2-ms.R lib $SL/ms-sweep-lib.tsv sweep 1:20
run slopes2-mssum-sweep "$RS" $K/slopes2-slopes2-mssum.R $SL/ms-sweep-base.tsv $SL/ms-sweep-lib.tsv
fresh slopes2-ms-lane-base $SL/ms-lane-base.tsv
run slopes2-ms-lane-base "$RS" $K/slopes2-slopes2-ms.R base $SL/ms-lane-base.tsv lane 1:40
fresh slopes2-ms-lane-lib $SL/ms-lane-lib.tsv
run slopes2-ms-lane-lib "$RS" $K/slopes2-slopes2-ms.R lib $SL/ms-lane-lib.tsv lane 1:40
run slopes2-mssum-lane "$RS" $K/slopes2-slopes2-mssum.R $SL/ms-lane-base.tsv $SL/ms-lane-lib.tsv
fresh slopes2-mscost-base $SL/mscost-base.tsv
run slopes2-mscost-base "$RS" $K/slopes2-slopes2-mscost.R base $SL/mscost-base.tsv
fresh slopes2-mscost-lib $SL/mscost-lib.tsv
run slopes2-mscost-lib "$RS" $K/slopes2-slopes2-mscost.R lib $SL/mscost-lib.tsv
run slopes2-mscostsum "$RS" $K/slopes2-slopes2-mscostsum.R $SL/mscost-base.tsv $SL/mscost-lib.tsv

# -------------------------------------------- nlpole2: lane nlstop2's
# survey (bodies with no pole), 25 jobs per arm from
# dev/nlpole2-acc.jobs.tpl, before (rellib-r27) then after (rellib-r28),
# one at a time (the lane ran 2 at a time). Each item's output is copied
# to $O/nlpole2/<set>-<arm>/<file>, where nlpole2-accsum reads it.
NJ=dev/nlpole2-acc.jobs.tpl
sv_each() { # callback: arm set file envs args
  local arm log envs cmd sset file
  for arm in before after; do
    while IFS='|' read -r log envs cmd <&3; do
      [ -z "$log" ] && continue
      case "$log" in \#*) continue ;; esac
      sset=$(basename "$(dirname "$log")")
      sset=${sset%-ARM}
      file=$(basename "$log")
      envs=${envs/NLPOLE2_ARM=ARM/NLPOLE2_ARM=$arm}
      "$1" "$arm" "$sset" "$file" "$envs" "${cmd#dev/nlpole2-survey.R }"
    done 3< "$NJ"
  done
}
sv_run() {
  local item="nlpole2-sv-$1-$2-${3%.*}"
  # shellcheck disable=SC2086
  run "$item" env $4 "$RS" $N-survey.R $5
  if want "$item" && [ -f "$O/$item.txt" ]; then
    mkdir -p "$O/nlpole2/$2-$1"
    cp "$O/$item.txt" "$O/nlpole2/$2-$1/$3"
  fi
}
sv_each sv_run
run nlpole2-accsum bash $K/nlpole2-nlpole2-accsum.sh before after

# -------------------------------------------- gpjoint: the 660-row grid
# and its 80 control rows. Arm off (0.87.1's three marginal functions,
# read from gp-start-base.R) and arm lane (the merged build) in one
# process; each row's reference from the lane's grid-base-*.log. Rows
# files and base logs are read READ-ONLY from frmtmb-wt-gpjoint.
GA=$K/gpjoint-gpjoint
run gpjoint-fgrid-a "$RS" $GA-fgrid.R $GJ/rows-a.txt
run gpjoint-fgrid-b "$RS" $GA-fgrid.R $GJ/rows-b.txt
run gpjoint-fgrid-ctrl "$RS" $GA-fgrid.R $GJ/rows-ctrl.txt
run gpjoint-sum "$RS" $GA-sum.R off,lane $GJ/grid-base-rv.log \
  $GJ/grid-base-lane.log $GJ/grid-base-n160.log $O/gpjoint-fgrid-a.txt \
  $O/gpjoint-fgrid-b.txt
run gpjoint-check "$RS" $GA-check.R \
  "$GJ/grid-base-rv.log,$GJ/grid-base-lane.log,$GJ/grid-base-n160.log" \
  "$O/gpjoint-fgrid-a.txt,$O/gpjoint-fgrid-b.txt"
run gpjoint-sum-ctrl "$RS" $GA-sum.R off,lane $GJ/grid-base-ctrl.log \
  $O/gpjoint-fgrid-ctrl.txt
run gpjoint-check-ctrl "$RS" $GA-check.R $GJ/grid-base-ctrl.log \
  $O/gpjoint-fgrid-ctrl.txt

echo "KT END $(date '+%Y-%m-%d %H:%M:%S')" | tee -a "$Q"
