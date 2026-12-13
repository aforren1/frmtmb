#!/usr/bin/env bash
# Bring the five committed branches of design round d089 into the release
# tree, from the commits (git show <sha>:<path>), not from their working
# trees. Every one of them adds files under dev/ only, plus one hunk of
# dev/test-backlog.md each (four of them): the adds are written as the
# commit holds them; the backlog is rebuilt by dev/rel089-d089-backlog.pl.
#
#   bash dev/rel089-d089.sh
set -euo pipefail
export GIT_OPTIONAL_LOCKS=0
REL=/c/Users/adf44/source/r/frmtmb-wt-rel089
cd "$REL"
OUT=$REL/dev/rel089-log/lists
[ "$(git rev-parse --short=8 HEAD)" = bb39de74 ] || { echo "not on bb39de74"; exit 1; }
for s in cecd0b06 2c972b8d b7185a07 9ca0e136 2baaff07; do
  [ "$(git rev-parse --short=8 "$s^")" = bb39de74 ] || { echo "$s not on bb39de74"; exit 1; }
  bad=$(git show --name-status --format= "$s" | awk -F'\t' '$2 !~ /^dev\// || ($1 != "A" && $2 != "dev/test-backlog.md")')
  [ -z "$bad" ] || { echo "$s changes outside the expected set:"; echo "$bad"; exit 1; }
  git show --name-status --format= "$s" | awk -F'\t' '$1 == "A" {print $2}' > "$OUT/d089-$s.txt"
  n=0
  while IFS= read -r p; do
    [ ! -e "$p" ] || { echo "exists: $p"; exit 1; }
    mkdir -p "$(dirname "$p")"
    git show "$s:$p" > "$p"
    n=$((n+1))
  done < "$OUT/d089-$s.txt"
  echo "$s: $n files"
done
echo "D089 DONE"
