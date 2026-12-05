#!/usr/bin/env bash
# The union merges (NEWS files, the backlog, the upstream list) can drop
# a line that two lanes' inserts share, such as "- Status: not
# reported." at the end of an entry. For each lane and each union file
# it takes, every added or changed block of the lane's diff against
# 51f65ffe must appear, as contiguous lines, in the given copy of the
# file, blank lines and headings aside (the release renames headings and
# groups sections) (default: the release tree's, read from <copy dir>/<path> when a
# directory is given). Prints each block that is missing.
#   bash dev/rel087-unioncheck.sh [<copy dir>]
set -uo pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
REL=$R/frmtmb-wt-rel087
C=${1:-$REL}
T=$(mktemp -d "$REL/dev/rel087-log/uc.XXXXXX"); trap 'rm -rf "$T"' EXIT
miss=0; nb=0
for p in NEWS.md extensions/frmtmb.sample/NEWS.md extensions/frmtmb.survival/NEWS.md \
         extensions/frmtmb.eam/NEWS.md extensions/frmtmb.latent/NEWS.md \
         dev/test-backlog.md dev/upstream-bugs.md; do
  git -C "$REL" show "51f65ffe:$p" | tr -d '\r' > "$T/base"
  tr -d '\r' < "$C/$p" > "$T/rel"
  for l in compois cox gpby misc ordbeta ordinal ppout trunc; do
    tr -d '\r' < "$R/frmtmb-wt-$l/$p" > "$T/lane"
    cmp -s "$T/base" "$T/lane" && continue
    diff --unchanged-line-format= --old-line-format= --new-line-format='%L' \
      --changed-group-format='@@BLOCK@@%c'\''\012'\''%>' \
      --new-group-format='@@BLOCK@@%c'\''\012'\''%>' "$T/base" "$T/lane" |
      awk -v d="$T" 'BEGIN{n=0} /^@@BLOCK@@$/{n++; next} {print > (d "/blk" n)}'
    for b in "$T"/blk*; do
      [ -e "$b" ] || continue
      nb=$((nb + 1))
      perl -e 'local $/; open F, "<", $ARGV[0]; $b = <F>; open G, "<", $ARGV[1]; $r = <G>;
               for ($b, $r) { s/^(?:#[^
]*|[ 	]*)
//mg }
               exit(length($b) == 0 || index($r, $b) >= 0 ? 0 : 1)' "$b" "$T/rel" ||
        { miss=$((miss + 1)); echo "MISSING $l $p: $(head -c 300 "$b" | tr '\n' '|')"; }
      rm -f "$b"
    done
  done
done
echo "UNION CHECK: $nb blocks, $miss missing"
