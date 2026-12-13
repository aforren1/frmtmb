#!/usr/bin/env bash
# Trial merge of the multi-lane text files on scratch copies, in a given
# lane order; prints the conflict count per file. Writes nothing in git.
#   bash dev/rel089-trial.sh <lane> ...
set -uo pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
REL=$R/frmtmb-wt-rel089
T=$(mktemp -d "$REL/dev/rel089-log/trial.XXXXXX")
trap 'rm -rf "$T"' EXIT
tot=0
while read -r k p lanes; do
  [ "$p" = R/cert-flat.R ] && continue
  case "$p" in NEWS.md|*/NEWS.md|dev/test-backlog.md|dev/upstream-bugs.md|man/*|*/man/*|NAMESPACE) continue;; esac
  git -C "$REL" show "bb39de74:$p" | tr -d '\r' > "$T/base"; cp "$T/base" "$T/cur"
  c=0
  for l in "$@"; do
    case " $lanes " in *" $l "*) ;; *) continue;; esac
    tr -d '\r' < "$R/frmtmb-wt-$l/$p" > "$T/lane"
    git merge-file -q "$T/cur" "$T/base" "$T/lane"; rc=$?
    [ $rc -eq 0 ] || { echo "  $p: conflict ($rc) at lane $l"; c=$((c+rc)); }
  done
  tot=$((tot+c))
done < "$REL/dev/rel089-log/overlap.txt"
echo "order $*: $tot conflict hunks"
