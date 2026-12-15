#!/usr/bin/env bash
# Lane startchk, after drive1: r2cases' new cases and the R2 items.
#   A: the new controls and NOREPRO, draw 0, on the lane's build and on
#      rellib-r31 (gated T3 controls: acceptance 0 warned).
#   B: the R2 item cases, 20 ulp draws, both libraries.
#   C: smooth_sd_refit's design cases, path on and off, the lane's build.
#   E: d-alias-ri-reml and n-alias-ri-ml8 with starts = 16, the lane's build.
#   D: d-sn-nest-limit (about 70 s a fit on rellib-r31), 5 draws, both.
#   T: the interleaved a/b/c timing on the final build (the [JOIN] arm of
#      this build is join-m2: no code change since but comments).
# Two R processes at a time. Run from the worktree root:
#   bash dev/startchk-drive2.sh
cd /c/Users/adf44/source/r/frmtmb-wt-startchk || exit 1
NEW="C:/Users/adf44/source/r/wt-startchk-lib;C:/Users/adf44/source/r/rellib-r31"
OLD="C:/Users/adf44/source/r/rellib-r31"
O=dev/startchk-out
newc="c-ext-spat-sar-complete c-gp-2d-gau c-gp-exact-gau c-gp-exact-pois
c-gp-hsgp-gau c-gp-hsgp-pois c-gp-ri-gau c-mo-bern c-mo-cum c-mo-gau c-mo-pois
c-mo-ri-gau c-nl-asym-gau c-nl-logis-gau c-nl-logis-ri c-nl-mm-gau c-nl-pois
c-nl-satur-gam c-ssr-f11-s14 c-ssr-f11-s46 c-ssr-f11-s5 c-ssr-f11-s8
c-ssr-smre-s20 n-alias-ri-ml8"
items="d-gp-hbypois d-gp-hsgp-sigz d-nl-ridge-band d-nl-ridge-weakprior
d-nl-ridge-weakprior-s78 d-nl-ridge-weakprior-s79 d-nl-body-asym
d-alias-ri-reml n-alias-ri-ml8 d-slope-grbyz d-nl-hill-step d-nl-cumpow-s22"
arm() {  # <lib> <out> <draws> <ids>
  mkdir -p "$2/logs"
  echo "$4" | tr ' ' '\n' | grep . | FC_MAX_DRAWS=$3 xargs -P 2 -I{} bash -c \
    'bash dev/fitcorpus/rscript.sh dev/startchk-corpus/run.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$1" "$2"
  bash dev/fitcorpus/rscript.sh dev/startchk-corpus/bind.R "$2" > "$2/logs/bind.log" 2>&1
  echo "ARM $2 $(tail -n 1 "$2/logs/bind.log") $(date +%T)"
}
echo "START $(date +%T)"
arm "$NEW" $O/new2-new 1 "$newc"
arm "$OLD" $O/new2-base 1 "$newc"
arm "$NEW" $O/items-new 20 "$items"
arm "$OLD" $O/items-base 20 "$items"
# E: the alias items with the opt-in frmtmb_control(starts = 16), the
# lane's build, 20 draws (evidence only; closes nothing)
mkdir -p $O/alias16/logs
printf "d-alias-ri-reml\nn-alias-ri-ml8\n" | FC_STARTS=16 FC_MAX_DRAWS=20 xargs -P 2 -I{} bash -c \
  'bash dev/fitcorpus/rscript.sh dev/startchk-run-fs.R "$0" "$1" {} 0 > "$1/logs/{}.log" 2>&1' "$NEW" $O/alias16
bash dev/fitcorpus/rscript.sh dev/startchk-corpus/bind.R $O/alias16 > $O/alias16/logs/bind.log 2>&1
echo "ARM $O/alias16 $(tail -n 1 $O/alias16/logs/bind.log) $(date +%T)"
mkdir -p $O/ssr
bash dev/fitcorpus/rscript.sh dev/startchk-smoothsd.R "$NEW" $O/ssr > $O/ssr/smoothsd.log 2>&1
echo "SSR $(tail -n 1 $O/ssr/smoothsd.log) $(date +%T)"
arm "$NEW" $O/snlim-new 5 "d-sn-nest-limit" &
arm "$OLD" $O/snlim-base 5 "d-sn-nest-limit" &
wait
mkdir -p $O/timing2/logs
cat $O/timing-ids.txt | xargs -P 2 -I{} bash -c \
  'bash dev/fitcorpus/rscript.sh dev/startchk-timing.R "$0" dev/startchk-out/timing2 {} > dev/startchk-out/timing2/logs/{}.log 2>&1' "$NEW"
echo "TIMING2 $(ls $O/timing2/*.tsv 2>/dev/null | wc -l) $(date +%T)"
echo "STARTCHK DRIVE2 DONE ssr=$(test -s $O/ssr/onoff.tsv && echo yes || echo no) $(date +%T)"
