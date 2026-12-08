#!/usr/bin/env bash
# The release tree's copies of lane routeb's eight paths as they stood when
# routeb copied the tree (2026-12-07 17:40), so the release commit can hold
# them and routeb's own commit follow it. Rebuilt, not saved at the time:
#   R/autoscale.R, R/confint.R, R/se-check.R: the merge replayed from
#     259949fc with every lane that takes the path, in merge order;
#   R/fit.R: the same replay, with the conflict resolved as at the merge
#     (both arguments; gp_relin passed in the multi-start's call);
#   man/diagnose.Rd, tests/testthat/test-slope-center.R: the one lane's file
#     (seremeas, slopes2);
#   NEWS.md, dev/test-backlog.md: routeb's file less the lines routeb added
#     (pure insertions: NEWS 308 to 337; backlog 5168 and 5460 to 5519).
# Each result is checked: its diff to routeb's file must have exactly the
# hunk headers measured before routeb's files were taken (dev/rel088-log.md).
# Output LF, in dev/rel088-log/preroutb/<path>; the release copy of NEWS for
# the release commit (with the consolidation's cost edits) is
# dev/rel088-log/preroutb/NEWS.release.md: the release tree's NEWS less the
# same 30 lines.
#   bash dev/rel088-preroutb.sh
set -euo pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
REL=$R/frmtmb-wt-rel088
RB=$R/frmtmb-wt-routeb
O=$REL/dev/rel088-log/preroutb
T=$O/tmp
mkdir -p $T $O/R $O/man $O/tests/testthat $O/dev
ORDER="port224 compoisk parity4 aldglobal2 gpjoint slopes2 nlpole2 gpdraw silent3 seremeas"
replay() {  # path -> stdout
  local p=$1 rc
  git -C $REL show "259949fc:$p" | tr -d '\r' > $T/base
  cp $T/base $T/cur
  for l in $ORDER; do
    [ -e "$R/frmtmb-wt-$l/$p" ] || continue
    tr -d '\r' < "$R/frmtmb-wt-$l/$p" > $T/lane
    cmp -s $T/base $T/lane && continue
    rc=0; git merge-file -q -L rel -L base -L "$l" $T/cur $T/base $T/lane || rc=$?
    [ "$rc" = 0 ] || [ "$p" = R/fit.R ] || { echo "replay conflict $p $l" >&2; exit 1; }
  done
  cat $T/cur
}
replay R/autoscale.R > $O/R/autoscale.R
replay R/confint.R > $O/R/confint.R
replay R/se-check.R > $O/R/se-check.R
replay R/fit.R | perl -0pe '
  s/<<<<<<< rel\n(\s+gp_relin = NULL)\) \{\n=======\n(\s+multistart = TRUE\) \{\n)>>>>>>> slopes2\n/$1,\n$2/ or die "no conflict block";
  s/^(\s+)gp_body = gp_body, starts_cold = cold_start,\n\s+multistart = FALSE\)/$1gp_body = gp_body, starts_cold = cold_start,\n$1gp_relin = gp_relin, multistart = FALSE)/m or die "no recursive call"' > $O/R/fit.R
tr -d '\r' < $R/frmtmb-wt-seremeas/man/diagnose.Rd > $O/man/diagnose.Rd
tr -d '\r' < $R/frmtmb-wt-slopes2/tests/testthat/test-slope-center.R > $O/tests/testthat/test-slope-center.R
tr -d '\r' < $RB/NEWS.md | sed '308,337d' > $O/NEWS.md
tr -d '\r' < $RB/dev/test-backlog.md | sed '5460,5519d; 5168d' > $O/dev/test-backlog.md
tr -d '\r' < $REL/NEWS.md > $T/relnews
# the release NEWS less routeb's block: find routeb's 30 lines in it
first=$(tr -d '\r' < $RB/NEWS.md | sed -n '308p')
n=$(grep -nxF -- "$first" $T/relnews | cut -d: -f1)
[ "$(echo "$n" | wc -l)" = 1 ] || { echo "routeb's first NEWS line is not unique in the release NEWS" >&2; exit 1; }
cmp -s <(sed -n "${n},$((n + 29))p" $T/relnews) <(tr -d '\r' < $RB/NEWS.md | sed -n '308,337p') ||
  { echo "routeb's NEWS block differs in the release NEWS" >&2; exit 1; }
sed "${n},$((n + 29))d" $T/relnews > $O/NEWS.release.md
declare -A WANT=([R/autoscale.R]="1168a1169,1226 1372c1430,1446 1435a1510,1546 2230c2341 2233,2236c2344,2349 2238c2351,2354 2244a2361,2369 2267a2393,2401 2274a2409,2413 2930a3070,3134"
  [R/confint.R]="1690c1690,1694 1830,1831c1834,1843 1875a1888,1890"
  [R/fit.R]="1989c1989 7803a7804,7821 7812c7830"
  [R/se-check.R]="393a394,397"
  [man/diagnose.Rd]="73c73,77"
  [tests/testthat/test-slope-center.R]="329a330,468"
  [NEWS.md]="307a308,337"
  [dev/test-backlog.md]="5167a5168 5458a5460,5519")
bad=0
for p in "${!WANT[@]}"; do
  got=$(diff $O/$p <(tr -d '\r' < $RB/$p) | grep -E '^[0-9]' | tr '\n' ' ' | sed 's/ $//' || true)
  if [ "$got" = "${WANT[$p]}" ]; then echo "OK $p"; else echo "MISMATCH $p: $got"; bad=1; fi
done
# the release NEWS differs from the pre-routeb NEWS by the cost edits alone
echo "release NEWS against pre-routeb NEWS: $(diff $O/NEWS.md $O/NEWS.release.md | grep -E '^[0-9]' | tr '\n' ' ')"
rm -rf $T
[ $bad = 0 ] && echo "PREROUTB OK" || { echo "PREROUTB FAILED"; exit 1; }
