#!/usr/bin/env bash
# frmtmb 0.86.0 consolidation: the lanes' key tables (ordmix, drawlaw,
# smallsilent, gp of the round of 2026-11-30), rerun on the merged build
# (rellib-r25, frmtmb 0.86.0); "base" arms read rellib-r24 (0.85.0). ONE R
# process at a time: every item runs in the foreground and the next starts
# only when it has ended. Each Rscript runs a script file (never -e), alone
# in its command. Per item: stdout and stderr to dev/rel086-log/kt/<item>.txt,
# and on this driver's stdout
#   KT <item> start <time>
#   KT <item> end <time> exit <code>
#   KT <item> lib: ... (the lib lines the item's log printed)
# and finally the line "KT END". What each item should show is in
# dev/rel086-kt/expected.md.
#
# Usage: bash dev/rel086-kt/run-queue.sh [item-or-pattern ...]
#   No argument runs every item in the order below: cheap items first,
#   then the ordmix weight battery, the gp cost grid, the drawlaw fires
#   and last the ordmix defer battery (the longest, about 72 min).
#   An argument is an item name or a quoted shell pattern ('gp-*').
#   Summary items (*-sum, ordmix-rvsum, -rvsurvey, -llobj, drawlaw-cmp3,
#   drawlaw-csum-*) read the logs or files of the items before them: run
#   those first.
# Estimated total at one process: about 3 h 20 min (expected.md). None of
# the items is optional by that budget; the base arms of the ordmix defer
# battery (ordmix-defer-base-*, about 36 min) are the first to drop if
# time is short, since the lane's own base arm (rellib-r23) is on record.
set -u
REL=/c/Users/adf44/source/r/frmtmb-wt-rel086
cd "$REL" || exit 1
# Rtools goes at the END of PATH (Rscript under Git Bash with Rtools first
# segfaults).
. "$REL/dev/rel086-env.sh"
export TMP=C:/Users/adf44/AppData/Local/Temp/2
export TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-rel086/dev/stan-cache
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R25=C:/Users/adf44/source/r/rellib-r25
K=dev/rel086-kt
O=dev/rel086-log/kt
OM=$O/ordmix-out
OD=$O/drawlaw-out
OG=$O/gp-out
mkdir -p "$OM/rv" "$OD" "$OG"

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

# The scripts print their library as "lib: <path> ...", "lib <path>" or
# "arm <arm> lib <path>"; every form is a "lib" word, an optional colon,
# then a path or "frmtmb". The driver line always reads "KT <item> lib: ".
LIBRE='(^|[[:space:]])lib:?[[:space:]]+([A-Za-z]:[/\\]|/|frmtmb)'

# run <item> <command ...>: the command alone, in the foreground.
run() {
  local item=$1
  shift
  want "$item" || return 0
  echo "KT $item start $(date '+%Y-%m-%d %H:%M:%S')"
  "$@" > "$O/$item.txt" 2>&1
  local rc=$?
  echo "KT $item end $(date '+%Y-%m-%d %H:%M:%S') exit $rc"
  if grep -a -q -E "$LIBRE" "$O/$item.txt"; then
    grep -a -E "$LIBRE" "$O/$item.txt" | head -n 4 | tr -d '\r' |
      sed -E -e 's/^lib:?[[:space:]]+//' -e "s|^|KT $item lib: |"
  else
    echo "KT $item lib: (none printed; no frmtmb loaded, the script prints none, or it failed first)"
  fi
  return 0
}

# ------------------------------------------- the consolidation's probes
# merge steps 2, 3 and 6 (dev/rel086-gpdefer.R, -gpdraw.R, -ce-slope.R)
R24=C:/Users/adf44/source/r/rellib-r24
run cons-gpdefer-r25 "$RS" dev/rel086-gpdefer.R $R25
run cons-gpdefer-r24 "$RS" dev/rel086-gpdefer.R $R24
run cons-gpdraw-r25 "$RS" dev/rel086-gpdraw.R $R25
run cons-gpdraw-r24 "$RS" dev/rel086-gpdraw.R $R24
run cons-ce-slope "$RS" dev/rel086-ce-slope.R

# ------------------------------------------------------------- cheap items
# smallsilent 6062/6084 (GEV tails), 6084 Hessian band, 6128, 6254
S=$K/smallsilent-smallsilent
for a in lane base; do
  run smallsilent-gevtail-$a "$RS" $S-gevtail.R $a
  run smallsilent-ls600-$a "$RS" $S-ls600.R $a
  run smallsilent-anova-$a "$RS" $S-anova.R $a
  run smallsilent-handboot-$a "$RS" $S-ce-handboot.R $a
done

# ordmix 5597: the bare gap function, the NaN point (base), the floor
M=$K/ordmix-ordmix
run ordmix-lss-lane "$RS" $M-r86-lss.R lane
run ordmix-lss-base "$RS" $M-r86-lss.R base
run ordmix-nan3-base "$RS" $M-r86-nan3.R
run ordmix-floor-base "$RS" $M-rv-floor.R base $OM/rv/floor-base.rds
run ordmix-floor-lane "$RS" $M-rv-floor.R lane $OM/rv/floor-lane.rds
run ordmix-floor-sum "$RS" $M-rv-floor-sum.R
# ordmix 5653: the scale probe, the weighted cum_cum seeds, the ulp checks
run ordmix-wprobe-base "$RS" $M-r86-wprobe.R base $OM/wprobe-base.txt
run ordmix-wprobe-lane "$RS" $M-r86-wprobe.R lane $OM/wprobe-lane.txt
run ordmix-wcc-base "$RS" $M-r86-wcc.R base $OM/wcc-base.txt
run ordmix-wcc-lane "$RS" $M-r86-wcc.R lane $OM/wcc-lane.txt
run ordmix-ulps-5653 "$RS" $M-r86-ulps.R lane 5653 $OM/ulps-5653.txt
run ordmix-ulps-5582 "$RS" $M-r86-ulps.R lane 5582 $OM/ulps-5582.txt
# ordmix 5611: the SE list beside the degenerate warning, and its absent case
run ordmix-diag-lane "$RS" $M-r86-diag.R lane 1 $OM/diag-lane.txt
run ordmix-absent5611-lane "$RS" $M-r86-absent5611.R lane $OM/absent5611-lane.txt
# ordmix 5653 sweep, cum_sratio, 20 seeds; the script appends to its TSV
for a in base lane; do
  if want ordmix-wsweep-$a; then rm -f "$OM/wsweep-$a-cum_sratio.tsv"; fi
  run ordmix-wsweep-$a "$RS" $M-r86-wsweep.R $a cum_sratio 1:20 \
    $OM/wsweep-$a-cum_sratio.tsv
done
run ordmix-wsweep-sum bash $K/kt-ordmix-wsweep-sum.sh \
  $OM/wsweep-base-cum_sratio.tsv $OM/wsweep-lane-cum_sratio.tsv

# drawlaw: history, routes and the unfired bit-identity, the pool prefix,
# the cost rows, the pool's k and ESS
DL=$K/drawlaw-drawlaw
run drawlaw-hist "$RS" $DL-rv-hist.R $R25
run drawlaw-route-lib "$RS" $DL-rv-route.R $R25 r25
run drawlaw-route-base "$RS" $DL-rv-route.R base r24
run drawlaw-cmp3 "$RS" $DL-rv-cmp3.R
run drawlaw-fr2 "$RS" $DL-rv-fr2.R $R25
run drawlaw-cost-base "$RS" $DL-cost.R base
run drawlaw-cost-lib "$RS" $DL-cost.R $R25
run drawlaw-poolk "$RS" $DL-poolk.R $R25 slpw:12 mix101 \
  mix40:mixture_poisson:boundary:5 mix40:mixture_gaussian:boundary:20 \
  mix40:mixture_cumulative:interior:12

# gp 4991 (exact white limit) and 6403 (REML/profile draws)
G=$K/gp-gp
for a in lane base; do
  for st in probe fresh; do
    run gp-exact-$a-$st env R_PARALLEL_PORT=11981 "$RS" $G-exact.R $a $st
  done
done
for q in q1 q2 q3 q4; do
  run gp-ex1-lane-$q env R_PARALLEL_PORT=11981 "$RS" $G-exact1.R lane $q
done
for a in lane base; do
  run gp-reml-$a-gauss env R_PARALLEL_PORT=11981 "$RS" $G-reml-draw.R $a gaussian
  run gp-reml-$a-pois env R_PARALLEL_PORT=11981 "$RS" $G-reml-draw.R $a poisson
done

# -------------------------------------------------------- medium items
# ordmix 5653 battery: rv-w parts U and W and the survey, base then lane,
# then the summaries; the survey script appends to its TSV
for a in base lane; do
  for p in U W; do
    run ordmix-rvw-$a-$p "$RS" $M-rv-w.R $a $p $OM/rv/w-$a-$p.rds
  done
  if want ordmix-survey-$a; then rm -f "$OM/rv/survey-$a.tsv"; fi
  run ordmix-survey-$a "$RS" $M-rv-survey.R $a 1:10 $OM/rv/survey-$a.tsv
done
run ordmix-rvsum "$RS" $M-r86-rvsum.R $OM/rv
run ordmix-rvsurvey "$RS" $M-r86-rvsurvey.R $OM/rv
run ordmix-llobj "$RS" $M-rv-llobj.R
# ordmix short check: scales around and below 1 (w2 raw, w3 per positive mean)
for a in base lane; do
  run ordmix-w2-$a "$RS" $M-rv-w2.R $a W $OM/rv/w2-$a-W.rds 0.001,0.01,0.99,1.01
done
run ordmix-w2-sum "$RS" $M-rv-w2-sum.R w2
for a in base lane; do
  run ordmix-w3-$a "$RS" $M-rv-w3.R $a W $OM/rv/w3-$a-W.rds 0.98,0.999,1,1.001,1.02
done
run ordmix-w3-sum "$RS" $M-rv-w2-sum.R w3 0.999 1.001

# gp 6390 cost grid (two halves, joined) and the scope counts
run gp-gscost-1to5 env R_PARALLEL_PORT=11981 "$RS" $G-gscost.R 1:5
run gp-gscost-6to10 env R_PARALLEL_PORT=11981 "$RS" $G-gscost.R 6:10
if want gp-gscost-sum; then
  cat "$O/gp-gscost-1to5.txt" "$O/gp-gscost-6to10.txt" > "$OG/r86-gscost-all.txt"
fi
run gp-gscost-sum bash $K/gp-gp-gscostsum.sh $OG/r86-gscost-all.txt
run gp-scope-sz env R_PARALLEL_PORT=11981 "$RS" $G-rv-scope.R sz 1:4
run gp-scope-gamma env R_PARALLEL_PORT=11981 "$RS" $G-rv-scope.R gamma 1:4
run gp-scope-sum bash $K/gp-gp-rv-scopesum.sh $O/gp-scope-sz.txt \
  $O/gp-scope-gamma.txt
# gp 4991 roundings: rep 3 seeds 2 and 4, y * (1 + 2e-15 k), k 0 to 20
run gp-exact-jit env R_PARALLEL_PORT=11981 "$RS" $G-exact.R lane fresh 3 \
  "c(2,4)" 0:20

# -------------------------------------------------------------- long items
# drawlaw 5478 fires at 20000 draws, in two parts so that the warn-only
# mean |log ratio| covers the same 8 fits as fires-lane-wo.txt; then the
# ratios to the lane's brms 2.23.0 reference (no brms run here)
run drawlaw-fires-wo "$RS" $DL-fires.R $R25 S0.1:14 S0.1:16 S0.1:24 S0.2:8 \
  slpw:14 slpw:15 slpw:18 slp10:10 prsp:1 prsp:10
run drawlaw-fires-slpw12 "$RS" $DL-fires.R $R25 slpw:12
run drawlaw-csum-wo bash $K/drawlaw-drawlaw-csum.sh $O/drawlaw-fires-wo.txt \
  lane norm
run drawlaw-csum-slpw12 bash $K/drawlaw-drawlaw-csum.sh \
  $O/drawlaw-fires-slpw12.txt lane norm

# ordmix 5582 defer battery: 4 designs by 2 families by 40 seeds per arm,
# merged build first, then the 0.85.0 base. The script appends to its TSV,
# so each design has its own TSV, emptied before its run; the summary reads
# every defer-<arm>-cum*.tsv of the arm.
for a in lane base; do
  for fam in cum_cum cum_sratio; do
    for spec in "int 300 20" "int 1000 50" "slope 300 20" "slope 1000 50"; do
      set -- $spec
      it=ordmix-defer-$a-$fam-$1$2
      if want "$it"; then rm -f "$OM/defer-$a-$fam-$1$2.tsv"; fi
      run "$it" "$RS" $M-r86-defer.R $a $fam $1 $2 $3 1:40 \
        $OM/defer-$a-$fam-$1$2.tsv
    done
  done
done
run ordmix-defer-sum "$RS" $M-r86-defer-sum.R base lane

echo "KT END"
