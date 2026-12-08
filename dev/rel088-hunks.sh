#!/usr/bin/env bash
# For each path two or more lanes of the round of 2026-12-05 change, the
# base line ranges and enclosing functions of each lane's hunks against
# 259949fc (diff on LF copies), so the merge order can keep adjacent
# hunks of two lanes from meeting. Adapted from dev/rel087-hunks.sh.
#   bash dev/rel088-hunks.sh > dev/rel088-log/hunks.txt
set -uo pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
REL=$R/frmtmb-wt-rel088
T=$(mktemp -d "$REL/dev/rel088-log/hunks.XXXXXX")
trap 'rm -rf "$T"' EXIT
while read -r k p lanes; do
  case "$p" in NEWS.md|*/NEWS.md|dev/test-backlog.md|dev/upstream-bugs.md|man/*|*/man/*|NAMESPACE) continue;; esac
  git -C "$REL" show "259949fc:$p" | tr -d '\r' > "$T/base"
  for l in $lanes; do
    tr -d '\r' < "$R/frmtmb-wt-$l/$p" > "$T/lane"
    diff "$T/base" "$T/lane" | grep -E '^[0-9]' | while read -r h; do
      s=$(printf '%s' "$h" | sed -E 's/^([0-9]+).*/\1/')
      fn=$(head -n "$s" "$T/base" | grep -E '^[A-Za-z_.][A-Za-z0-9_.]* <- function' | tail -1 | sed 's/ <- function.*//')
      echo "$p $l $h in ${fn:-<top>}"
    done
  done
done < "$REL/dev/rel088-log/overlap.txt"
