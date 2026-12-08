#!/usr/bin/env bash
# Lane seremeas, fix round: the review's scripts (dev/reviews/seremeas-rv-*.R)
# on the lane's build, and dev/seremeas-small2.R on the designs of
# test-se-axis.R over 20 ulp draws, two R processes at a time. Logs in
# dev/seremeas-fix3-out/.
WT=/c/Users/adf44/source/r/frmtmb-wt-seremeas
cd "$WT" || exit 1
O=$WT/dev/seremeas-fix3-out
mkdir -p "$O"
export PATH="$PATH:/c/rtools45/usr/bin:/c/rtools45/x86_64-w64-mingw32.static.posix/bin"
export NOT_CRAN=true
R="/c/Program Files/R/R-4.6.1/bin/Rscript.exe"
pair() {
  "$R" $1 > "$O/$2.log" 2>&1 &
  local p1=$!
  "$R" $3 > "$O/$4.log" 2>&1 &
  local p2=$!
  wait $p1 $p2
}
echo "RVRUN start $(date '+%F %T')"
pair "dev/reviews/seremeas-rv-1.R lane" rv1-lane \
     "dev/reviews/seremeas-rv-4.R lane" rv4-lane
pair "dev/reviews/seremeas-rv-7.R lane" rv7-lane \
     "dev/reviews/seremeas-rv-8.R lane" rv8-lane
pair "dev/reviews/seremeas-rv-2.R lane" rv2-lane \
     "dev/reviews/seremeas-rv-3.R lane 4 0 6 1 2 1:2 0:4" rv3-K4g0d6-lane
pair "dev/reviews/seremeas-rv-3.R lane 3 1 6 1 3 1:2 0:4" rv3-K3g1d6-lane \
     "dev/reviews/seremeas-rv-3.R lane 2 1 5 0.5 2.5 1:2 0:4" rv3-K2g1d5-lane
pair "dev/reviews/seremeas-rv-3.R lane 2 0 7 1 2 6:7 0:4" rv3-K2g0d7s6-lane \
     "dev/reviews/seremeas-rv-5.R lane 2 0 7 1 2 7 0:4" rv5-K2g0d7s7-lane
pair "dev/reviews/seremeas-rv-5.R lane 4 0 6 1 2 1 0:4" rv5-K4g0d6s1-lane \
     "dev/reviews/seremeas-rv-5.R lane 3 1 6 1 3 1 0:4" rv5-K3g1d6s1-lane
pair "dev/seremeas-small2.R lane 2 0 1 0:19" small2-K2g0-s1 \
     "dev/seremeas-small2.R lane 2 1 2 0:19" small2-K2g1-s2
pair "dev/seremeas-small2.R lane 3 0 3 0:19" small2-K3g0-s3 \
     "dev/seremeas-small2.R lane 3 1 1 0:19" small2-K3g1-s1
pair "dev/reviews/seremeas-rv-6.R lane 1 0:19" rv6-K4-s1 \
     "dev/reviews/seremeas-rv-6.R lane 2 0:19" rv6-K4-s2
pair "dev/reviews/seremeas-guards-inv.R lane 3 1 7 1 0:19" inv-K3g1d7s1 \
     "dev/reviews/seremeas-guards-inv.R lane 2 1 7 2 0:19" inv-K2g1d7s2
pair "dev/reviews/seremeas-guards-inv.R lane 4 0 6 1 0:19" inv-K4g0d6s1 \
     "dev/reviews/seremeas-guards-g1.R lane yr 1 0:19" g1-lane-yr
echo "RVRUN done $(date '+%F %T')"
