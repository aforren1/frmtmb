#!/usr/bin/env bash
# The lists dev/rel087-commit.sh's drift guard exempts, computed from the
# trees: CONS_EDITS, the single-lane paths whose release copy differs
# from the lane's (line endings aside), and MULTI_EXEMPT, the lane:path
# pairs of multi-lane paths whose lane copy neither merges into the
# release copy unchanged nor gives it by a replay of the merge in its
# order. The union-merged NEWS files, the backlog, the upstream list and
# roxygen's man/ and NAMESPACE are exempt as in the commit script. Each
# entry is a consolidation edit the record names; run it after the last
# edit and paste its two lines into the commit script.
#   bash dev/rel087-consedits.sh
set -euo pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
REL=$R/frmtmb-wt-rel087
B=51f65ffe
LANES="trunc compois ordinal ordbeta misc cox gpby ppout"
SKIP='^(dev/(review-[^/]*-out[^/]*/|[^/]*-equiv-out[^/]*/|review-[^/]*-merge/|[^/]*\.progress$|[^/]*\.done$|reviews/[^/]*-rv-base/|reviews/[^/]*-rv-base-[^/]*$)|\.github/scripts/__pycache__/)'
EX='^(NEWS\.md|extensions/[^/]*/NEWS\.md|dev/test-backlog\.md|dev/upstream-bugs\.md|man/.*\.Rd|NAMESPACE|extensions/[^/]*/man/.*\.Rd|extensions/[^/]*/NAMESPACE)$'
T=$(mktemp -d "$REL/dev/rel087-log/ce.XXXXXX"); trap 'rm -rf "$T"' EXIT
for l in $LANES; do
  bash "$REL/dev/rel087-list.sh" "$R/frmtmb-wt-$l" | cut -c4- | { grep -vE "$SKIP" || true; } | sed "s#^#$l #"
done > "$T/all"
awk '{c[$2]++} END {for (p in c) print c[p], p}' "$T/all" > "$T/count"
cons=""; multi=""
while read -r l p; do
  k=$(awk -v p="$p" '$2 == p {print $1}' "$T/count")
  if [ "$k" = 1 ]; then
    cmp -s <(tr -d '\r' < "$R/frmtmb-wt-$l/$p") <(tr -d '\r' < "$REL/$p") || cons="$cons $p"
    continue
  fi
  [[ "$p" =~ $EX ]] && continue
  git -C "$REL" show "$B:$p" 2>/dev/null | tr -d '\r' > "$T/base" || : > "$T/base"
  tr -d '\r' < "$REL/$p" > "$T/rel"; tr -d '\r' < "$R/frmtmb-wt-$l/$p" > "$T/lane"
  rc=0; git merge-file -p "$T/rel" "$T/base" "$T/lane" > "$T/out" 2>/dev/null || rc=$?
  if [ "$rc" = 0 ] && cmp -s "$T/out" "$T/rel"; then continue; fi
  cp "$T/base" "$T/cur"; ok=1
  for q in $LANES; do
    grep -qxF "$q $p" "$T/all" || continue
    tr -d '\r' < "$R/frmtmb-wt-$q/$p" > "$T/lane"
    git merge-file -q "$T/cur" "$T/base" "$T/lane" 2>/dev/null || { ok=0; break; }
  done
  [ "$ok" = 1 ] && cmp -s "$T/cur" "$T/rel" && continue
  multi="$multi $l:$p"
done < "$T/all"
echo "CONS_EDITS ($(echo $cons | wc -w)):$cons"
echo "MULTI_EXEMPT ($(echo $multi | wc -w)):$multi"
