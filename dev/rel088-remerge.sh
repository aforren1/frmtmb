#!/usr/bin/env bash
# Rebuild given paths of the release tree from 259949fc by merging, in the
# merge order of dev/rel088-merge.sh, every lane whose file differs from
# the base, reading each lane's CURRENT file: for a lane that changed a
# path after the first merge (silent3's user decision of 2026-12-06).
# Same rules as dev/rel088-merge.sh: LF-normalized three-way merge-file,
# --union for NEWS, the backlog and the upstream list, the release
# copy's line endings kept. The previous release copy is saved as
# dev/rel088-log/remerge/<path>.before. Writes only inside the release
# tree. A path the consolidation edited after the merge must have those
# edits applied again by hand.
#   bash dev/rel088-remerge.sh <path> ...
set -euo pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
REL=$R/frmtmb-wt-rel088
BASE=259949fc
ORDER="port224 compoisk parity4 aldglobal2 gpjoint slopes2 nlpole2 gpdraw silent3"
UNION='^(NEWS\.md|extensions/[^/]*/NEWS\.md|dev/test-backlog\.md|dev/upstream-bugs\.md)$'
OUT=$REL/dev/rel088-log/remerge
mkdir -p "$OUT/tmp"
for p in "$@"; do
  b=$OUT/tmp/base; m=$OUT/tmp/m; t=$OUT/tmp/t
  if git -C "$REL" cat-file -e "$BASE:$p" 2>/dev/null; then
    git -C "$REL" show "$BASE:$p" | tr -d '\r' > "$b"
  else
    : > "$b"
  fi
  cp "$b" "$m"
  used=""
  for l in $ORDER; do
    f=$R/frmtmb-wt-$l/$p
    [ -e "$f" ] || continue
    tr -d '\r' < "$f" > "$t"
    cmp -s "$b" "$t" && continue
    if [[ "$p" =~ $UNION ]]; then
      git merge-file --union -L rel -L base -L "$l" "$m" "$b" "$t"
    else
      set +e; git merge-file -L rel -L base -L "$l" "$m" "$b" "$t"; rc=$?; set -e
      [ "$rc" -eq 0 ] || echo "CONFLICT $p at $l ($rc)"
    fi
    used="$used $l"
  done
  mkdir -p "$(dirname "$OUT/$p")"
  cp -p "$REL/$p" "$OUT/$p.before"
  if [ "$(tr -dc '\r' < "$REL/$p" | head -c 1 | wc -c)" -gt 0 ]; then
    sed 's/$/\r/' "$m" | perl -0pe 's/\r\z//' > "$REL/$p"
  else
    cp "$m" "$REL/$p"
  fi
  echo "REMERGED $p from:$used"
done
