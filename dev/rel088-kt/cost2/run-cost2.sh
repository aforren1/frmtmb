#!/usr/bin/env bash
# frmtmb 0.88.0 consolidation, cost queue 2: the cost and time figures
# that NEWS.md ("# frmtmb 0.88.0") and the roxygen help state for lanes
# aldglobal2, slopes2, gpjoint and gpdraw, remeasured with the lanes' own
# scripts and designs. Each copy in this directory differs from the
# lane's script only in its library paths, its output path and the path
# of the setup file it sources (dev/rel088-kt/cost2/); expected.md lists
# each difference.
# Libraries: every "lane" or "lib" arm reads .libPaths(c(rellib-r28, user
# library)), frmtmb 0.88.0. Every "base" arm reads .libPaths(c(rellib-r27,
# user library)), frmtmb 0.87.1. gpjoint's "off" arm is 0.87.1's three
# start functions injected into the 0.88.0 namespace, in the same process
# as its "lane" arm, as the lane ran it. gpdraw-chol-2000 loads no
# package (base R and its BLAS only).
# ONE R process at a time: every item runs in the foreground and the next
# starts only when it has ended. Each Rscript runs a script file, alone in
# its command. Per item: stdout and stderr to dev/rel088-kt/cost2/out/
# <item>.txt, and one line "ITEM <item> exit <code> <end time> <seconds>s"
# appended to dev/rel088-kt/cost2/out/queue.txt; the last line written is
# "COST2 END <date>". What each item should show, and how each figure is
# formed from it, is in dev/rel088-kt/cost2/expected.md.
#
# Usage: bash dev/rel088-kt/cost2/run-cost2.sh [item-or-pattern ...]
#   No argument runs every item in the order below (about 55 min, at
#   most about 75 min; expected.md). An argument is an item name or a quoted shell pattern
#   ('aldglobal2-boot-*'). The two gpjoint-sum-* items read the outputs
#   of gpjoint-fgrid-a and gpjoint-fgrid-ctrl: run those first.
# Read-only inputs in lane trees (gitignored there): gpjoint's
# gp-start-base.R, rows-a.txt, rows-ctrl.txt and grid-base-*.log in
# C:/Users/adf44/source/r/frmtmb-wt-gpjoint/dev/gpjoint-out/.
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
K=dev/rel088-kt/cost2
O=dev/rel088-kt/cost2/out
Q=$O/queue.txt
mkdir -p "$O"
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

# run <item> <command ...>: the command alone, in the foreground.
run() {
  local item=$1
  shift
  want "$item" || return 0
  local t0 t1 rc line
  t0=$(date +%s)
  echo "COST2 $item start $(date '+%Y-%m-%d %H:%M:%S')"
  "$@" > "$O/$item.txt" 2>&1
  rc=$?
  t1=$(date +%s)
  line="ITEM $item exit $rc $(date '+%Y-%m-%dT%H:%M:%S') $((t1 - t0))s"
  echo "$line" >> "$Q"
  echo "$line"
  grep -a -E '^(lib:|ARM |arm |R R version)' "$O/$item.txt" | head -n 2 |
    tr -d '\r' | sed "s|^|COST2 $item hdr: |"
  return 0
}

echo "COST2 START $(date '+%Y-%m-%d %H:%M:%S') args: $*" >> "$Q"

# -------------------------------------------- gpdraw: a field alone at
# 2000 positions, one draw's dense work (no package loaded)
G=$K/gpdraw-gpdraw
run gpdraw-chol-2000 "$RS" $G-rv-chol.R 2000

# -------------------------------------------- aldglobal2: the quantile
# model's search inside frm(), design E (bf(y ~ x, quantile ~ z)), CPU
# minimum over reps after a warm-up, as dev/aldglobal2-fixrun.sh step 6
A=$K/aldglobal2-aldglobal2
run aldglobal2-cost-E200-lane "$RS" $A-cost.R lane E 200 1:5 3
run aldglobal2-cost-E1000-lane "$RS" $A-cost.R lane E 1000 1:3 1
run aldglobal2-cost-E5000-lane "$RS" $A-cost.R lane E 5000 1:2 1
# "Before, a fit took 0.05 s": the lane's figure is the elapsed median of
# the base multi-start table (dev/aldglobal2-ms.sh, ms1-base-E.txt)
run aldglobal2-ms-E-base "$RS" $A-multistart.R base E 1:40
# Cross-check, not a lane run: the cost script's own base arm on the same
# seeds, so that both sides of the sentence are read the same way
run aldglobal2-cost-E200-base "$RS" $A-cost.R base E 200 1:5 3

# -------------------------------------------- aldglobal2: frm_bootstrap()
# per replicate, base and lane alternated (dev/aldglobal2-fixrun.sh step 3)
for rep in 1 2; do
  for arm in base lane; do
    run aldglobal2-boot-$arm-200-r$rep "$RS" $A-rv-boot.R $arm 200 20 1
  done
done
for arm in base lane; do
  run aldglobal2-boot-$arm-1000 "$RS" $A-rv-boot.R $arm 1000 5 1
done

# -------------------------------------------- aldglobal2: the quadrature
# route on 120 rows (nested and cens() rows), then the 200-fit count at
# 80 and 100 rows (dev/aldglobal2-fixrun.sh step 4, dev/aldglobal2-elfrun.sh)
run aldglobal2-route-base "$RS" $A-rv-route.R base
run aldglobal2-route-lane "$RS" $A-rv-route.R lane
run aldglobal2-elfcount3-base "$RS" $A-elfcount3.R base "c(0.1, 0.25, 0.5, 1)" auto
run aldglobal2-elfcount3-lane "$RS" $A-elfcount3.R lane "c(0.1, 0.25, 0.5, 1)" auto

# -------------------------------------------- slopes2: the first joint
# read at 6006 joint parameters; at 3510 with the saved size after
# fitted(); the vcov() memo at 3508 (and 208)
S=$K/slopes2-slopes2
run slopes2-cost-base "$RS" $S-cost.R base
run slopes2-cost-lib "$RS" $S-cost.R lib
run slopes2-rvcost-base "$RS" $S-rv-cost.R base 4000
run slopes2-rvcost-lib "$RS" $S-rv-cost.R lib 4000
run slopes2-memo-base "$RS" $S-memo.R base
run slopes2-memo-lib "$RS" $S-memo.R lib

# -------------------------------------------- gpdraw: a draw beside
# (1 | g) at 500 positions, 0.87.1 (the review's base) and 0.88.0
run gpdraw-time-500-base "$RS" $G-rv-time.R base 500 50
run gpdraw-time-500-lane "$RS" $G-rv-time.R lane 500 50

# -------------------------------------------- gpjoint: the two starts
# against the working start alone. Arms off and lane in one process per
# row; bymix is in rows-a.txt, hsmix in rows-ctrl.txt (rows-b.txt has
# neither). References from the lane's grid-base-*.log.
GA=$K/gpjoint-gpjoint
run gpjoint-fgrid-a "$RS" $GA-fgrid.R $GJ/rows-a.txt
run gpjoint-fgrid-ctrl "$RS" $GA-fgrid.R $GJ/rows-ctrl.txt
run gpjoint-sum-a "$RS" $GA-sum.R off,lane $GJ/grid-base-rv.log \
  $GJ/grid-base-lane.log $GJ/grid-base-n160.log $O/gpjoint-fgrid-a.txt
run gpjoint-sum-ctrl "$RS" $GA-sum.R off,lane $GJ/grid-base-ctrl.log \
  $O/gpjoint-fgrid-ctrl.txt

echo "COST2 END $(date '+%Y-%m-%d %H:%M:%S')" | tee -a "$Q"
