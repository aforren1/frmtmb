#!/usr/bin/env bash
# Release review of 0.85.0: replay the eight-lane merge independently of
# dev/rel085-merge.sh and say, per path, whether the release copy equals
# the replay. Read-only on every tree: git show, hash-object (no -w),
# ls-files, merge-file on scratch copies under GIT_OPTIONAL_LOCKS=0.
#   bash dev/reviews/rel085-review-replay.sh
set -euo pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
REL=$R/frmtmb-wt-rel085
BASE=00c68f48
ORDER="gratia cumse slopecenter parity3 smoothsd aldglobal nlpole quadanchor"
OUT=$REL/dev/reviews/rel085-review-out/replay
rm -rf "$OUT"; mkdir -p "$OUT/w" "$OUT/diffs"
UNION='^(NEWS\.md|extensions/[^/]*/NEWS\.md|dev/test-backlog\.md|dev/upstream-bugs\.md)$'
# lanes per path, from the dry run's take lists (take_list, independent of
# rel085-list.sh; the two agree for all eight lanes)
: > "$OUT/pairs"
for l in $ORDER; do
  sed 's/^ *//' "$REL/dev/rel085-log/commit-dry-$l.txt" | sed "s#^#$l\t#" >> "$OUT/pairs"
done
cut -f2 "$OUT/pairs" | sort -u > "$OUT/paths"
res=$OUT/result.tsv; : > "$res"
i=0
while IFS= read -r p; do
  i=$((i+1)); w=$OUT/w
  if git -C "$REL" cat-file -e "$BASE:$p" 2>/dev/null; then
    git -C "$REL" show "$BASE:$p" | tr -d '\r' > "$w/base"; inbase=1
  else : > "$w/base"; inbase=0; fi
  cp "$w/base" "$w/cur"
  lanes=$(awk -F'\t' -v p="$p" '$2 == p { print $1 }' "$OUT/pairs" | tr '\n' ' ')
  st=ok
  for l in $lanes; do
    if [ ! -e "$R/frmtmb-wt-$l/$p" ]; then st="lane-deleted:$l"; continue; fi
    tr -d '\r' < "$R/frmtmb-wt-$l/$p" > "$w/lane"
    if [ "$inbase" = 0 ]; then
      # a new file: the first lane's copy; a second lane must agree
      if [ -s "$w/cur" ] && ! cmp -s "$w/cur" "$w/lane"; then st="added-differs:$l"; fi
      cp "$w/lane" "$w/cur"; continue
    fi
    rc=0
    if [[ "$p" =~ $UNION ]]; then git merge-file -q --union "$w/cur" "$w/base" "$w/lane" || rc=$?
    else git merge-file -q "$w/cur" "$w/base" "$w/lane" || rc=$?; fi
    [ "$rc" = 0 ] || st="conflict:$l"
  done
  if [ -e "$REL/$p" ]; then
    tr -d '\r' < "$REL/$p" > "$w/rel"
    if cmp -s "$w/cur" "$w/rel"; then eq=EQUAL; else eq=DIFF
      d=$(printf '%s' "$p" | tr '/' '_')
      diff -u "$w/cur" "$w/rel" > "$OUT/diffs/$d.diff" || true; fi
  else eq=MISSING; fi
  printf '%s\t%s\t%s\t%s\n' "$p" "$eq" "$st" "$lanes" >> "$res"
done < "$OUT/paths"
# paths the release tree changes against base that no lane takes
sed 's/^ *//' "$REL/dev/rel085-log/commit-dry-rel085.txt" | sort -u > "$OUT/relpaths"
comm -23 "$OUT/relpaths" "$OUT/paths" > "$OUT/cons-only"
echo "paths $(wc -l < "$OUT/paths"); EQUAL $(grep -c $'\tEQUAL\t' "$res" || true); DIFF $(grep -c $'\tDIFF\t' "$res" || true); MISSING $(grep -c $'\tMISSING\t' "$res" || true)"
echo "consolidation-only paths: $(wc -l < "$OUT/cons-only")"
echo "REPLAY END"
