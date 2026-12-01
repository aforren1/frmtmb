#!/usr/bin/env bash
# frmtmb 0.85.0 consolidation: the lanes' key tables, rerun on the merged
# build (rellib-r24; "before" arms read rellib-r23). ONE R process at a
# time: every item runs in the foreground and the next starts only when it
# has ended. Each Rscript runs a script file (never -e), alone in its
# command. Per item: stdout and stderr to dev/rel085-log/kt/<item>.txt, and
# on this driver's stdout
#   KT <item> start <time>
#   KT <item> end <time> exit <code>
#   KT <item> lib: ... (the lib lines the item's log printed)
# and finally the line "KT END". What each item should show is in
# dev/rel085-kt/expected.md.
#
# Usage: bash dev/rel085-kt/run-queue.sh [item-or-pattern ...]
#   No argument runs every item in the order below (cheap items first;
#   the slopecenter grids, the nlpole survey and the quadanchor sweep last).
#   An argument is an item name or a quoted shell pattern ('nlpole-sv-*').
#   Summary items (slopecenter-grid-sum, -rbcmp, -rr4-cmp, smoothsd-nomove-sum,
#   quadanchor-identcmp, -table, nlpole-accsum) read the logs or files of
#   the items before them: run those first.
# The OpenBLAS arms of the quadanchor sweep are NOT here: see
# dev/rel085-kt/quadanchor-ob-sweep.sh.
set -u
REL=/c/Users/adf44/source/r/frmtmb-wt-rel085
cd "$REL" || exit 1
# Rtools goes at the END of PATH (Rscript under Git Bash with Rtools first
# segfaults).
. "$REL/dev/rel085-env.sh"
export TMP=C:/Users/adf44/AppData/Local/Temp/2
export TEMP=C:/Users/adf44/AppData/Local/Temp/2
export NOT_CRAN=true
export R_MAKEVARS_USER=C:/Users/adf44/Documents/.R/Makevars.win
export FRMTMB_STAN_CACHE=C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/stan-cache
RS="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
R24=C:/Users/adf44/source/r/rellib-r24
K=dev/rel085-kt
O=dev/rel085-log/kt
mkdir -p "$O/slopecenter-log" "$O/nlpole-out"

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
  echo "KT $item start $(date '+%Y-%m-%d %H:%M:%S')"
  "$@" > "$O/$item.txt" 2>&1
  local rc=$?
  echo "KT $item end $(date '+%Y-%m-%d %H:%M:%S') exit $rc"
  if grep -a -q '^lib' "$O/$item.txt"; then
    grep -a '^lib' "$O/$item.txt" | head -n 4 | sed "s|^|KT $item |"
  else
    echo "KT $item lib: (none printed; no frmtmb loaded, or it failed first)"
  fi
  return 0
}

# ------------------------------------------------------------- cheap items
# slopecenter G2 REML part C (dev/reviews/slopecenter-rr3-acc.R C)
run slopecenter-acc-C "$RS" $K/slopecenter-slopecenter-rr3-acc.R C
# slopecenter F1 predictions() (dev/reviews/slopecenter-rr2-mfx3.R after)
run slopecenter-rr2-mfx3 "$RS" $K/slopecenter-slopecenter-rr2-mfx3.R after
# slopecenter cost: before and after in separate processes, one at a time
run slopecenter-cost-before "$RS" $K/slopecenter-slopecenter-rr3-cost.R before
run slopecenter-cost-after "$RS" $K/slopecenter-slopecenter-rr3-cost.R after
# slopecenter short check (fix round 4): mfx, sand, cmp, reml
run slopecenter-rr4-mfx-before "$RS" $K/slopecenter-slopecenter-rr4-short.R mfx before
run slopecenter-rr4-mfx-after "$RS" $K/slopecenter-slopecenter-rr4-short.R mfx after
run slopecenter-rr4-sand-before "$RS" $K/slopecenter-slopecenter-rr4-short.R sand before
run slopecenter-rr4-sand-after "$RS" $K/slopecenter-slopecenter-rr4-short.R sand after
run slopecenter-rr4-cmp "$RS" $K/slopecenter-slopecenter-rr4-short.R cmp
run slopecenter-rr4-reml-after "$RS" $K/slopecenter-slopecenter-rr4-short.R reml after
# slopecenter G1 reviewer table (dev/reviews/slopecenter-rr3-mfx.R)
run slopecenter-rr3-mfx "$RS" $K/slopecenter-slopecenter-rr3-mfx.R
# slopecenter F1/F2 vcov TRUE, ~ g and emmeans (dev/slopecenter-r3mfx.R)
run slopecenter-r3mfx "$RS" $K/slopecenter-slopecenter-r3mfx.R

# parity3: 10000-level timing, then the sparse vs dense routes
run parity3-perf env P3R_ARM=lane P3R_LEVELS=1000,5000,10000 \
  "$RS" $K/parity3-parity3-review-perf.R
run parity3-route "$RS" $K/parity3-parity3-short-route.R

# cumse: item 4915, then ulp k = 2, 7
run cumse-cumlost "$RS" $K/cumse-cumse-cumlost.R lane 2 4000
run cumse-ref4915 "$RS" $K/cumse-cumse-review-ref4915.R lane 2
run cumse-flat-i4915 "$RS" $K/cumse-cumse-short-flat.R lane i4915 2
run cumse-ref-cum "$RS" $K/cumse-cumse-ref-cum.R s30 2 lane
run cumse-ulp-k2k7 "$RS" $K/cumse-cumse-short-cum7.R lane 1 "c(2,7)"

# smoothsd: no-move halves and their summary, then the add8 cost
run smoothsd-nomove-a env SMOOTHSD_ARM=after \
  "$RS" $K/smoothsd-smoothsd-nomove.R "f11 add4 pois2 t2 hetsig" 1:20
run smoothsd-nomove-b env SMOOTHSD_ARM=after \
  "$RS" $K/smoothsd-smoothsd-nomove.R "f11reml f11prof byfac binom gamshape" 1:20
run smoothsd-nomove-sum "$RS" $K/smoothsd-smoothsd-sum-nomove.R \
  $O/smoothsd-nomove-a.txt $O/smoothsd-nomove-b.txt
run smoothsd-cost-add8 env SMOOTHSD_ARM=after \
  "$RS" $K/smoothsd-smoothsd-review-cost.R add8 3

# quadanchor: the 144 non-run-off fits, base then merged build, compared
run quadanchor-ident-base "$RS" $K/quadanchor-quadanchor-short3-ident.R base \
  $O/quadanchor-ident-base.rds
run quadanchor-ident-lib "$RS" $K/quadanchor-quadanchor-short3-ident.R lib \
  $O/quadanchor-ident-lib.rds
run quadanchor-identcmp "$RS" $K/quadanchor-quadanchor-short3-identcmp.R \
  $O/quadanchor-ident-base.rds $O/quadanchor-ident-lib.rds

# gratia 0.12.1 (user library) against the merged build
run gratia-arms "$RS" $K/gratia-gratia-arms.R user $R24
run gratia-seeds "$RS" $K/gratia-gratia-seeds.R user
run gratia-fac-seeds2 "$RS" $K/gratia-gratia-fac-seeds2.R user
run gratia-cases "$RS" $K/gratia-gratia-short2-cases.R

# aldglobal: proved-global (fit-end check, reference, multistart), then
# the silent-short counts by smoothing on both seed sets
run aldglobal-pend "$RS" $K/aldglobal-aldglobal-short-pend.R lane 1:40
run aldglobal-scale-collE "$RS" $K/aldglobal-aldglobal-review-scale.R lane collE 1:3
run aldglobal-multistart "$RS" $K/aldglobal-aldglobal-multistart.R lane \
  D,E,F5,F2,H5,H2 1:40
run aldglobal-scale-fixed "$RS" $K/aldglobal-aldglobal-review-scale.R lane \
  base,bin,coll,heavy,mix,offmu,p02,p98,scaled,ties,tiny,tiny5,wts,wtsint,yties 1:20
run aldglobal-scale-est "$RS" $K/aldglobal-aldglobal-review-scale.R lane \
  baseE,binE,heavyE,tiesE,mixE,tinyE,wtsE,wtsintE,ytiesE 1:12
run aldglobal-elfcount2 "$RS" $K/aldglobal-aldglobal-elfcount2.R lane \
  "c(0.1, 0.25, 0.5, 1)"
run aldglobal-short-elfcount "$RS" $K/aldglobal-aldglobal-short-elfcount.R \
  "c(0.1, 0.25, 0.5, 1)"

# nlpole: carried-warning counts (fix round 3 sets)
run nlpole-short-carried-a env REV_ARM=after \
  "$RS" $K/nlpole-nlpole-short-carried.R loose,clusters
run nlpole-short-carried-b env REV_ARM=after "$RS" $K/nlpole-nlpole-short-carried.R small
run nlpole-short-carried-c env REV_ARM=after "$RS" $K/nlpole-nlpole-short-carried.R student
run nlpole-short-carried-d env REV_ARM=after \
  "$RS" $K/nlpole-nlpole-short-carried.R pois,binom
run nlpole-carried-many env NLPOLE_ARM=after "$RS" $K/nlpole-nlpole-carried.R many,small
run nlpole-carried-one env NLPOLE_ARM=after "$RS" $K/nlpole-nlpole-carried.R one
run nlpole-carried2-pair env REV_ARM=after \
  "$RS" $K/nlpole-nlpole-short2-carried2.R pair,t2
run nlpole-carried2-five env REV_ARM=after "$RS" $K/nlpole-nlpole-short2-carried2.R five

# slopecenter G1 marginaleffects table (dev/slopecenter-g1meas.R <lib>)
run slopecenter-g1meas "$RS" $K/slopecenter-slopecenter-g1meas.R $R24

# -------------------------------------------------------------- long items
# slopecenter calibration grids, after arm (the before TSVs are the lane's)
L=$O/slopecenter-log
run slopecenter-calib-gau "$RS" $K/slopecenter-slopecenter-calib.R gau after \
  $L/calib-gau-r24.tsv
run slopecenter-calib-pois "$RS" $K/slopecenter-slopecenter-calib.R pois after \
  $L/calib-pois-r24.tsv
run slopecenter-calib2-gau "$RS" $K/slopecenter-slopecenter-calib2.R gau after \
  $L/calib2-gau-r24.tsv
run slopecenter-calib2-pois "$RS" $K/slopecenter-slopecenter-calib2.R pois after \
  $L/calib2-pois-r24.tsv
run slopecenter-grid-sum "$RS" $K/slopecenter-slopecenter-grid-sum.R before r24
# slopecenter out of sample: the script appends to its TSV, so start empty
if want slopecenter-oos; then rm -f "$L/oos-r24.tsv"; fi
run slopecenter-oos "$RS" $K/slopecenter-slopecenter-oos.R after $L/oos-r24.tsv
run slopecenter-rbcmp "$RS" $K/slopecenter-slopecenter-rbcmp.R r24 fix3

# nlpole no-pole survey: the 25 jobs of dev/nlpole-acc-after20.jobs, one at
# a time; each item log is copied to kt/nlpole-out/<set>-r24/<file>, where
# the accsum copy compares it with the lane's <set>-before/<file>.
sv() { # <item> <set> <file> <command ...>
  local item=$1 set=$2 file=$3
  shift 3
  run "$item" "$@"
  if want "$item"; then
    mkdir -p "$O/nlpole-out/$set-r24"
    cp "$O/$item.txt" "$O/nlpole-out/$set-r24/$file"
  fi
}
S=$K/nlpole-nlpole-survey.R
sv nlpole-sv-limit-A limit A.txt env NLPOLE_ARM=after REVIEW_PLACE=none \
  "$RS" $S dev/nlstop2-limit.R mm,decay,logis,emax 50,200,1000,2000 1:30
sv nlpole-sv-limit-B limit B.txt env NLPOLE_ARM=after REVIEW_PLACE=none \
  "$RS" $S dev/nlstop2-limit.R nlfs,poismm,bernlogis,hill 50,200,1000,2000 1:30
sv nlpole-sv-limit-Cprior limit Cprior.txt env NLPOLE_ARM=after REVIEW_PLACE=prior \
  "$RS" $S dev/nlstop2-limit.R logis,poismm,bernlogis,hill 50,200,1000,2000 1:30
sv nlpole-sv-limit-Cstart limit Cstart.txt env NLPOLE_ARM=after REVIEW_PLACE=start \
  "$RS" $S dev/nlstop2-limit.R logis,poismm,bernlogis,hill,fn_explin,fn_hillstep,fn_mmlin,fn_poismmlin 50,200,1000 1:10
for fam in gaussian poisson bernoulli binomial gamma cumulative; do
  sv nlpole-sv-fresh-$fam fresh $fam.log env NLPOLE_ARM=after \
    "$RS" $S dev/nlstop2-fresh.R $fam
  sv nlpole-sv-fresh2-$fam fresh2 $fam.log env NLPOLE_ARM=after REV_BODIES=logis3,gomp,sig4 \
    "$RS" $S dev/nlstop2-fresh2.R $fam
done
for fam in cumulative sratio cratio acat hurdle_cumulative bernoulli poisson gaussian gamma; do
  sv nlpole-sv-scan-$fam scan $fam.txt env NLPOLE_ARM=after \
    "$RS" $S dev/nlstop2-scan.R $fam
done
run nlpole-accsum bash $K/nlpole-nlpole-accsum.sh before r24

# quadanchor 189-fit sweep: the reference BLAS arm here (63 fits);
# QA_EXACT_TOL=1e-9, OPENBLAS_NUM_THREADS=4 and OPENBLAS_CORETYPE unset as
# dev/quadanchor-sweep.sh and dev/quadanchor-run.sh set them
for cs in alphax symsmall weak; do
  run quadanchor-sw-r24-ref-$cs env -u OPENBLAS_CORETYPE OPENBLAS_NUM_THREADS=4 \
    QA_EXACT_TOL=1e-9 "$RS" $K/quadanchor-quadanchor-probe.R lib $cs 0:20
done
# 5259 table rows for the reference BLAS (OpenBLAS rows are skipped until
# quadanchor-ob-sweep.sh has run)
run quadanchor-table "$RS" $K/quadanchor-quadanchor-table.R r24

echo "KT END"
