#!/usr/bin/env bash
# Lane seremeas: the counts the findings quote, generated from the logs.
#   bash dev/seremeas-summarize.sh
cd /c/Users/adf44/source/r/frmtmb-wt-seremeas/dev || exit 1
small() {
  local f="$1"
  [ -f "$f" ] || { echo "$f: missing"; return; }
  local n l rng
  n=$(grep -c RESULT "$f")
  l=$(grep RESULT "$f" | grep -vc "lost \[\]")
  rng=$(grep RESULT "$f" | grep "lost \[\]" |
          sed 's/.*pkg\/marg \([0-9.]*\)\.\.\([0-9.]*\) .*/\1 \2/' |
          awk 'NR==1{mn=$1;mx=$2} {if($1<mn)mn=$1; if($2>mx)mx=$2}
               END{if (NR) print mn".."mx; else print "none"}')
  printf "%-36s %2d of %2d draws lose the threshold; measured coef SE / reference %s\n" \
    "$f" "$l" "$n" "$rng"
}
echo "== cumulative REML x..x^7 (dev/seremeas-small.R <arm> K group seeds ks)"
for f in seremeas-small-base-K2g0.log seremeas-small-lane-K2g0.log \
         seremeas-small-lane-K2g0-s1.log \
         seremeas-small-base-K2g1.log seremeas-small-lane-K2g1.log \
         seremeas-small-base-K3g0.log seremeas-small-lane-K3g0.log \
         seremeas-small-lane-K3g0-s3.log seremeas-small-lane-K3g1-s1.log; do
  small "$f"
done
echo "== secant mock (dev/seremeas-secant.R <arm>)"
grep -h "lib:\|RESULT" seremeas-secant-base.log seremeas-secant-lane.log
echo "== new tests, base (rellib-r27) and lane"
for f in seremeas-t-base-axis.log seremeas-t-lane-axis.log \
         seremeas-t-base-selimit.log seremeas-t-lane-selimit.log; do
  printf "%-30s %s | %s\n" "$f" "$(grep -a '^lib' "$f" | cut -c1-60)" \
    "$(grep -a '^RESULT' "$f")"
  grep -a "^DETAIL \(FAIL\|ERROR\)" "$f" | sed 's/\] .*/]/' | sort | uniq -c
done
