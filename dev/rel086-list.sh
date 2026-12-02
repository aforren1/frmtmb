#!/usr/bin/env bash
# The paths a lane tree holds beyond its HEAD, read without git status or
# git diff (both refresh the index's stat data). Unlike dev/rel085-list.sh
# it compares against HEAD's tree, not the index: main moved the lanes of
# the round of 2026-11-30 onto 0.85.0 by a fast-forward plus a 3-way merge,
# and a lane's index can still hold the pre-move blob for some paths, so
# an index compare would list a moved path as modified or a 0.85.0 path
# as untracked. Every path of HEAD is hashed (git hash-object applies the
# path's CRLF filter, no -w) and kept when its content differs.
# Prints "<status> <path>" with status ?? (not in HEAD), D (in HEAD, gone)
# or " M" (in HEAD, content differs).
#
#   bash dev/rel086-list.sh <tree>
set -euo pipefail
export GIT_OPTIONAL_LOCKS=0
cd "$1"
mkdir -p /c/Users/adf44/source/r/frmtmb-wt-rel086/dev/rel086-log
tmp=$(mktemp -d /c/Users/adf44/source/r/frmtmb-wt-rel086/dev/rel086-log/list.XXXXXX)
trap 'rm -rf "$tmp"' EXIT
# blobs only (mode 100644/100755/120000); no submodules here
git ls-tree -r -z HEAD | tr '\0' '\n' | sed '/^$/d' |
  awk -F'\t' '{ split($1, m, " "); print $2 "\t" m[3] }' > "$tmp/head"
cut -f1 "$tmp/head" | sort > "$tmp/headpaths"
# an index entry absent from HEAD (a stale or staged add) counts as new
{ git ls-files -z --others --exclude-standard; git ls-files -z; } |
  tr '\0' '\n' | sed '/^$/d' | sort -u > "$tmp/others"
comm -23 "$tmp/others" "$tmp/headpaths" |
  while IFS= read -r p; do [ -e "$p" ] && printf '?? %s\n' "$p"; done || true
: > "$tmp/exist"
while IFS= read -r p; do
  if [ -e "$p" ] || [ -L "$p" ]; then printf '%s\n' "$p" >> "$tmp/exist"
  else printf 'D  %s\n' "$p"; fi
done < "$tmp/headpaths"
[ -s "$tmp/exist" ] || exit 0
paste -d '\t' "$tmp/exist" <(git hash-object --stdin-paths < "$tmp/exist") |
  awk -F'\t' 'NR == FNR { blob[$1] = $2; next }
              blob[$1] != $2 { print " M " $1 }' "$tmp/head" -
