#!/usr/bin/env bash
# The merge stamp of the 0.89.0 consolidation: for every path each R1 lane
# holds beyond bb39de74 (dev/rel089-list.sh, the merge's own skips
# aside), the sha256 of its LF-normalized content. Written once after the
# merge; dev/rel089-commit.sh reads it, so that a lane file that changed
# after the merge stops the commit, whatever the drift guard can tell
# from the release copy (three paths were merged by hand).
#   bash dev/rel089-stamp.sh write    # writes dev/rel089-merge-stamp.txt
#   bash dev/rel089-stamp.sh check    # exit 1 on any difference
set -euo pipefail
export GIT_OPTIONAL_LOCKS=0
R=/c/Users/adf44/source/r
REL=$R/frmtmb-wt-rel089
ST=$REL/dev/rel089-merge-stamp.txt
SKIP='^dev/([a-z0-9]+-corpus/|flat-basetests/|nestq-orig/)'
now() {
  for l in flat hmmst nestq cert sedrop; do
    bash "$REL/dev/rel089-list.sh" "$R/frmtmb-wt-$l" | cut -c4- |
      { grep -vE "$SKIP" || true; } | sort |
      while IFS= read -r p; do
        printf '%s %s %s\n' "$l" "$(tr -d '\r' < "$R/frmtmb-wt-$l/$p" | sha256sum | cut -c1-64)" "$p"
      done
  done
}
case "${1:-}" in
  write) now > "$ST"; echo "stamp: $(wc -l < "$ST") lane paths" ;;
  check)
    [ -s "$ST" ] || { echo "no stamp $ST"; exit 1; }
    if cmp -s <(tr -d '\r' < "$ST") <(now); then
      echo "stamp: $(wc -l < "$ST") lane paths as merged"
    else
      echo "LANE DRIFT: a lane changed after the merge"; diff <(tr -d '\r' < "$ST") <(now) | head -20; exit 1
    fi ;;
  *) echo "usage: write | check"; exit 1 ;;
esac
